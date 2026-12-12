#!/usr/bin/env python3
"""Run the complete Υ -> e+e- analysis including the weighted Bethe–Heitler continuum.

Executes and records:
  1. Full 1,000-file/helicity (4,000,000-event) weighted Bethe–Heitler continuum
     projections for proton-tagged and inclusive Yee selections at 9x130 and 9x275,
     plus comparison with the 20-file pilot templates.
  2. Simultaneous 3-state DSCB + smooth continuum (exp_quadratic, exp_linear, and
     floating-yield mc_template) mass fits on 8–12 GeV (50 MeV bins), asymmetric
     profile-likelihood intervals (including zero-bounded intervals), and 400-toy
     Poisson coverage/bias validation across:
       - Proton-tagged 9x275 at 2.5 fb^-1 (Paper Figure 28 configuration)
       - Proton-tagged 9x130 at 1.0 fb^-1 and 10.0 fb^-1
       - Inclusive 9x275 and 9x130 at 10.0 fb^-1
     evaluated at nominal EpIC benchmark normalization (1.0 x sigma_BH), identical-
     electron sensitivity scale (0.5 x sigma_BH), and signal-only baseline (0.0).
  3. Background-aware differential reoptimization and unfolding (pT^2, |t| via pT^2,
     W, y) with both BH continuum and cross-state Upsilon(mS != nS) radiative tails
     included in the reconstructed forward model, comparing +-2 sigma vs +-3 sigma
     reconstructed mass windows at 9x275 (2.5 fb^-1) and 9x130 (1.0 & 10.0 fb^-1).
  4. Inclusive 10 fb^-1 two-energy (9x130 vs 9x275) Signal + BH kinematic comparisons
     across all AN Figs. 10–12 panels (quarkonium, decay leptons, scattered electron,
     and |t| estimators).
"""
from __future__ import annotations

import argparse
import concurrent.futures
import csv
import hashlib
import json
import multiprocessing
import os
from pathlib import Path
import sys
import time
from typing import Any

import numpy as np

REPO = Path(__file__).resolve().parents[3]
for sub in ("", "analysis/scripts", "analysis/scripts/background", "plotting"):
    p = str(REPO / sub) if sub else str(REPO)
    if p not in sys.path:
        sys.path.insert(0, p)

from differential_bh import load_bh_candidates, run_differential_with_bh
from mass_fit_bh import BACKGROUND_MODELS, STATES, fit_and_profile_mass_bh, run_mass_fit_toys
from project_bh import MASS_REFERENCE, project as project_bh_templates
from two_energy_bh import compare_two_energies_inclusive_bh
from upsilon_esr.differential import exponential_bin_average
from upsilon_esr.mass_fit_intervals import compute_mass_fit_intervals
from upsilon_esr.reconstruction import SHAPE_NAMES, fit_combined_mass


BENCHMARK_PATH = REPO / "analysis/config/bh_generator_benchmark.json"
REOPT_9X275_CFG = REPO / "analysis/config/reoptimization_9x275_wy.json"
REOPT_9X130_CFG = REPO / "extensions/reoptimization_9x130/reoptimization_9x130.json"
PAPER_DIFF_AUDIT = (
    REPO
    / "paper/figure28_inputs/paper_figures/spectra/differential/upsilon_es_differential_audit.json"
)


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _load_mass_bins_50mev(csv_path: Path, scale_factor: float = 1.0) -> tuple[np.ndarray, np.ndarray]:
    """Load 0.025 GeV mass_bins.csv and rebin by 2 into the standard 80 x 50 MeV grid."""
    with csv_path.open(newline="") as f:
        rows = list(csv.DictReader(f))
    if len(rows) != 160:
        raise ValueError(f"Expected 160 bins (0.025 GeV) in {csv_path}; found {len(rows)}")
    low = np.array([float(r["low"]) for r in rows], dtype=float)
    high = np.array([float(r["high"]) for r in rows], dtype=float)
    edges_25 = np.r_[low, high[-1]]
    edges_50 = edges_25[::2]
    proj_25 = np.array([float(r["projected_yield"]) for r in rows], dtype=float) * float(scale_factor)
    proj_50 = proj_25.reshape(-1, 2).sum(axis=1)
    return edges_50, proj_50


def _signal_only_fit_and_intervals(
    edges: np.ndarray,
    signal_means: dict[str, np.ndarray],
    calibrations: dict[str, Any],
    lumi: float,
) -> dict[str, Any]:
    """Run the preserved signal-only 3-DSCB fit and profile intervals for baseline comparison."""
    fitted_components, fit_summary = fit_combined_mass(
        edges, signal_means, calibrations, float_common_shape=True
    )
    intervals = compute_mass_fit_intervals(
        edges,
        signal_means,
        calibrations,
        fit_summary,
        luminosity_invfb=lumi,
    )
    return {
        "fit_summary": fit_summary,
        "intervals": intervals,
        "fitted_components": {s: np.asarray(v, dtype=float).tolist() for s, v in fitted_components.items()},
        "fitted_total": np.sum([fitted_components[s] for s in STATES], axis=0).tolist(),
    }


def _compact_differential_case(entry: dict[str, Any]) -> dict[str, Any]:
    """Extract compact, deterministic, publication-complete records from a differential case."""
    if "inference" not in entry:
        return dict(entry)
    obs = entry["observable"]
    edges = entry["selected_edges"]
    bkg = entry["background_summary"]
    inf = entry["inference"]
    phys = entry["physics_summary"]
    out: dict[str, Any] = {
        "state": entry["state"],
        "observable": obs,
        "overall_status": entry["overall_status"],
        "component_validation": entry.get("component_validation"),
        "failed_checks": entry.get("failed_checks", []),
        "selected_edges": edges,
        "reco_edges": entry["reco_edges"],
        "fit_reco_indices": entry["fit_reco_indices"],
        "background_summary": bkg,
        "cross_section_scaling": entry["cross_section_scaling"],
        "physics_summary": phys,
        "bh_normalization_stress": entry["bh_normalization_stress"],
    }
    if obs in ("pt2", "abs_t_via_pt2"):
        sl = inf.get("slope", {})
        cov = inf.get("coverage_summary", {})
        coarse = inf.get("coarse", {})
        amp_pb = phys.get("amplitude_pb_per_GeV2")
        b_val = phys.get("b_slope_GeVminus2")
        fit_bins = []
        if amp_pb is not None and b_val is not None:
            low_arr = np.asarray(edges[:-1], dtype=float)
            high_arr = np.asarray(edges[1:], dtype=float)
            bin_avg = exponential_bin_average(low_arr, high_arr, float(b_val), amplitude=float(amp_pb))
            pts = phys.get("coarse_points_pb_per_GeV2") or [None] * len(low_arr)
            lo_pts = phys.get("coarse_sampling_lower_pb_per_GeV2") or [None] * len(low_arr)
            hi_pts = phys.get("coarse_sampling_upper_pb_per_GeV2") or [None] * len(low_arr)
            for i in range(len(low_arr)):
                fit_bins.append(
                    {
                        "x_low": float(low_arr[i]),
                        "x_high": float(high_arr[i]),
                        "mean": None if pts[i] is None else float(pts[i]),
                        "lower": None if lo_pts[i] is None else float(lo_pts[i]),
                        "upper": None if hi_pts[i] is None else float(hi_pts[i]),
                        "fit_bin_average_pb_per_GeV2": float(bin_avg[i]),
                        "included_in_fit": True,
                    }
                )
        out["slope_inference"] = {
            "status": sl.get("status"),
            "b": sl.get("b"),
            "interval_low": sl.get("interval_low"),
            "interval_high": sl.get("interval_high"),
            "amplitude_counts": sl.get("amplitude"),
            "deviance": sl.get("deviance"),
            "ndof": sl.get("ndof"),
            "toy_bias": sl.get("toy_bias"),
            "toy_sd": sl.get("toy_sd"),
            "standardized_bias": sl.get("standardized_bias"),
            "boundary_fraction": sl.get("boundary_fraction"),
            "failure_fraction": sl.get("failure_fraction"),
            "coverage_summary": cov,
            "coarse_unfolded": {
                "truth_expected": coarse.get("truth_expected"),
                "fitted_truth": coarse.get("fitted_truth"),
                "sampling_sd": coarse.get("sampling_sd"),
                "toy_lower": coarse.get("toy_lower"),
                "toy_upper": coarse.get("toy_upper"),
            },
            "fit_bins_pb_per_GeV2": fit_bins,
        }
        if "fine_cell_check" in entry:
            out["fine_cell_check"] = {
                "fine_truth_step": entry["fine_cell_check"]["fine_truth_step"],
                "b": entry["fine_cell_check"]["fit"].get("b"),
                "status": entry["fine_cell_check"]["fit"].get("status"),
            }
        out["stress_shifts"] = [
            {
                "kind": st["kind"],
                "scale": st.get("scale"),
                "tilt_GeVminus2": st.get("tilt_GeVminus2"),
                "applicability": st.get("applicability", "APPLICABLE"),
                "b": st.get("fit", {}).get("b"),
                "b_shift": (
                    float(st["fit"]["b"] - sl["b"])
                    if (st.get("fit", {}).get("b") is not None and sl.get("b") is not None)
                    else None
                ),
                "max_abs_pull": st.get("coarse_closure", {}).get("max_abs_pull"),
            }
            for st in entry.get("stress_tests", [])
        ]
    else:
        out["spectrum_inference"] = {
            "status": inf.get("status"),
            "bin_intervals": inf.get("bin_intervals"),
            "coverage_summary": inf.get("coverage_summary"),
            "coarse_unfolded": {
                "truth_expected": inf.get("coarse", {}).get("truth_expected"),
                "fitted_truth": inf.get("coarse", {}).get("fitted_truth"),
                "sampling_sd": inf.get("coarse", {}).get("sampling_sd"),
                "toy_lower": inf.get("coarse", {}).get("toy_lower"),
                "toy_upper": inf.get("coarse", {}).get("toy_upper"),
            },
        }
        out["stress_shifts"] = [
            {
                "kind": st["kind"],
                "scale": st.get("scale"),
                "tilt_dimensionless": st.get("tilt_dimensionless"),
                "applicability": st.get("applicability", "APPLICABLE"),
                "max_abs_pull": st.get("coarse_closure", {}).get("max_abs_pull"),
            }
            for st in entry.get("stress_tests", [])
        ]
    return out


def _execute_one_diff_run(task_args):
    (
        run_key,
        energy,
        base_cfg,
        lumi,
        win_sig,
        bh_scale,
        n_toys,
        obs_tuple,
        sig_roots_e,
        bh_npz_paths_e,
        rates_e,
        cache_file,
    ) = task_args
    if cache_file.is_file():
        cached = json.loads(cache_file.read_text())
        return run_key, cached, 0.0, True

    t0 = time.time()
    bh_streams_e = {h: load_bh_candidates(p) for h, p in bh_npz_paths_e.items()}
    res = run_differential_with_bh(
        base_cfg,
        sig_roots_e,
        bh_streams_e,
        rates_e,
        target_lumi_invfb=lumi,
        reco_mass_window_sigma=win_sig,
        bh_scale=bh_scale,
        observables=obs_tuple,
        states=STATES,
        proton_required=True,
        n_toys=n_toys,
    )
    compact_cases = {
        s: {obs: _compact_differential_case(res["cases"][s][obs]) for obs in res["cases"][s]}
        for s in res["cases"]
    }
    compact_record = {
        "run_key": run_key,
        "energy": energy,
        "target_lumi_invfb": lumi,
        "reco_mass_window_sigma": win_sig,
        "bh_scale": bh_scale,
        "observables": list(obs_tuple),
        "n_toys": n_toys,
        "summary": res["summary"],
        "cases": compact_cases,
    }
    cache_file.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = cache_file.with_suffix(f".{os.getpid()}.tmp.json")
    tmp_path.write_text(json.dumps(compact_record, indent=2, allow_nan=False) + "\n")
    os.replace(tmp_path, cache_file)
    return run_key, compact_record, time.time() - t0, False


def run_all(
    *,
    tagged_ws: Path,
    inclusive_ws: Path,
    bh_templates_dir: Path,
    bh_candidates_dir: Path,
    results_dir: Path,
    work_out_dir: Path,
    mass_toys: int = 400,
    diff_toys_primary: int = 400,
    diff_toys_secondary: int = 400,
    stages: tuple[str, ...] = ("projections", "mass", "differential", "two-energy"),
    diff_prefix: str | None = None,
    diff_workers: int = 2,
    allow_modified_signal: bool = False,
) -> dict[str, Path]:
    t_start = time.time()
    results_dir.mkdir(parents=True, exist_ok=True)
    work_out_dir.mkdir(parents=True, exist_ok=True)
    active = set(stages)
    if "all" in active:
        active = {"projections", "mass", "differential", "two-energy"}

    benchmark = json.loads(BENCHMARK_PATH.read_text())
    bh_summary_path = results_dir / "bh_continuum_summary.json"
    mass_out_path = results_dir / "mass_fits_with_bh.json"
    diff_out_path = results_dir / "differential_with_bh.json"
    diff_csv_path = results_dir / "differential_with_bh_summary.csv"
    two_energy_path = results_dir / "two_energy_inclusive_bh.json"

    # ------------------------------------------------------------------
    # 1. Full 1,000-file Bethe–Heitler continuum projections & pilot audit
    # ------------------------------------------------------------------
    if "projections" in active:
        print("[1/4] Projecting full 1,000-file/helicity BH continuum templates...", flush=True)
        bh_projections: dict[str, Any] = {}
        projection_specs = [
            ("9x275_tagged_L2p5", "9x275-hiacc", "tagged", 2.5, True),
            ("9x275_tagged_L10", "9x275-hiacc", "tagged", 10.0, False),
            ("9x130_tagged_L1", "9x130", "tagged", 1.0, False),
            ("9x130_tagged_L10", "9x130", "tagged", 10.0, False),
            ("9x275_inclusive_L10", "9x275-hiacc", "inclusive", 10.0, False),
            ("9x130_inclusive_L10", "9x130", "inclusive", 10.0, False),
        ]
        for key, setting, sel_short, lumi, fig28 in projection_specs:
            paths = [
                bh_templates_dir / f"{setting}_{sel_short}_hminus.json",
                bh_templates_dir / f"{setting}_{sel_short}_hplus.json",
            ]
            proj = project_bh_templates(
                paths,
                luminosity=lumi,
                figure28=fig28,
                generator_benchmark=True,
            )
            bh_projections[key] = proj

        pilot_comparisons = {}
        for key, setting, lumi, fig28 in (
            ("9x275_tagged_L2p5", "9x275-hiacc", 2.5, True),
            ("9x130_tagged_L1", "9x130", 1.0, False),
            ("9x130_tagged_L10", "9x130", 10.0, False),
        ):
            pilot_paths = [
                REPO / f"analysis/data/bh_pilot/{setting}_hminus.json",
                REPO / f"analysis/data/bh_pilot/{setting}_hplus.json",
            ]
            p_proj = project_bh_templates(
                pilot_paths, luminosity=lumi, figure28=fig28, generator_benchmark=True
            )
            f_proj = bh_projections[key]
            pilot_comparisons[key] = {
                "pilot_20_files_total_expected": p_proj["bh_expected_total"],
                "pilot_20_files_mc_error": p_proj["bh_template_mc_error_total"],
                "full_1000_files_total_expected": f_proj["bh_expected_total"],
                "full_1000_files_mc_error": f_proj["bh_template_mc_error_total"],
                "full_1000_files_integration_error": f_proj["bh_integration_error_total"],
                "mc_error_reduction_factor": (
                    p_proj["bh_template_mc_error_total"] / f_proj["bh_template_mc_error_total"]
                    if f_proj["bh_template_mc_error_total"] > 0
                    else None
                ),
            }

        unfiltered_dir = (REPO / "analysis/data/bh_full").resolve()
        unfiltered_comparisons = {}
        if bh_templates_dir.resolve() != unfiltered_dir and unfiltered_dir.is_dir():
            for key, setting, sel_short, lumi, fig28 in projection_specs:
                u_paths = [
                    unfiltered_dir / f"{setting}_{sel_short}_hminus.json",
                    unfiltered_dir / f"{setting}_{sel_short}_hplus.json",
                ]
                if all(p.is_file() for p in u_paths):
                    u_proj = project_bh_templates(
                        u_paths, luminosity=lumi, figure28=fig28, generator_benchmark=True
                    )
                    c_proj = bh_projections[key]
                    unfiltered_comparisons[key] = {
                        "unfiltered_total_expected": u_proj["bh_expected_total"],
                        "unfiltered_mc_error": u_proj["bh_template_mc_error_total"],
                        "selected_total_expected": c_proj["bh_expected_total"],
                        "selected_mc_error": c_proj["bh_template_mc_error_total"],
                        "bh_retention_fraction": (
                            c_proj["bh_expected_total"] / u_proj["bh_expected_total"]
                            if u_proj["bh_expected_total"] > 0
                            else None
                        ),
                        "mc_error_reduction_factor": (
                            u_proj["bh_template_mc_error_total"] / c_proj["bh_template_mc_error_total"]
                            if c_proj["bh_template_mc_error_total"] > 0
                            else None
                        ),
                    }

        summary_payload: dict[str, Any] = {
            "benchmark_source": str(BENCHMARK_PATH.relative_to(REPO)),
            "benchmark_sha256": _sha256(BENCHMARK_PATH),
            "pilot_vs_full_tagged_comparison": pilot_comparisons,
            "projections": bh_projections,
        }
        if unfiltered_comparisons:
            summary_payload["unfiltered_vs_selected_comparison"] = unfiltered_comparisons
        bh_summary_path.write_text(
            json.dumps(summary_payload, indent=2, allow_nan=False) + "\n"
        )
    elif "mass" in active:
        bh_projections = json.loads(bh_summary_path.read_text())["projections"]
    else:
        bh_projections = {}

    tag_runs = tagged_ws / "results/generated/runs"
    inc_runs = inclusive_ws / "results/generated/runs"

    run_map = {
        "9x275_tagged": {
            "1S": tag_runs / "rematch275-L2p5-1s/artifacts",
            "2S": tag_runs / "rematch275-prep-2s/artifacts",
            "3S": tag_runs / "rematch275-prep-3s/artifacts",
        },
        "9x130_tagged": {
            "1S": tag_runs / "rematch130-L1-1s/artifacts",
            "2S": tag_runs / "rematch130-L1-2s/artifacts",
            "3S": tag_runs / "rematch130-L1-3s/artifacts",
        },
        "9x275_inclusive": {
            "1S": inc_runs / "inc275-L10-1s/artifacts",
            "2S": inc_runs / "inc275-L10-2s/artifacts",
            "3S": inc_runs / "inc275-L10-3s/artifacts",
        },
        "9x130_inclusive": {
            "1S": inc_runs / "inc130-L10-1s/artifacts",
            "2S": inc_runs / "inc130-L10-2s/artifacts",
            "3S": inc_runs / "inc130-L10-3s/artifacts",
        },
    }

    # ------------------------------------------------------------------
    # 2. Simultaneous 3-state Upsilon + BH continuum mass fits & toys
    # ------------------------------------------------------------------
    if "mass" in active:
        print("[2/4] Running simultaneous 3-DSCB + BH continuum mass fits & Poisson toys...", flush=True)
        mass_scenarios = [
            ("9x275_tagged_L2p5", "9x275_tagged", "9x275", "proton-tagged", 2.5, 1.0),
            ("9x130_tagged_L1", "9x130_tagged", "9x130", "proton-tagged", 1.0, 1.0),
            ("9x130_tagged_L10", "9x130_tagged", "9x130", "proton-tagged", 10.0, 10.0),
            ("9x275_inclusive_L10", "9x275_inclusive", "9x275", "inclusive", 10.0, 1.0),
            ("9x130_inclusive_L10", "9x130_inclusive", "9x130", "inclusive", 10.0, 1.0),
        ]

        mass_results: dict[str, Any] = {}
        for scen_key, rkey, energy, selection, lumi, scale_from_csv in mass_scenarios:
            calibrations = {}
            sig_means = {}
            edges_50 = None
            for s in STATES:
                perf_dir = run_map[rkey][s] / "performance" / energy
                calibrations[s] = json.loads((perf_dir / "mass_fit.json").read_text())
                e50, m50 = _load_mass_bins_50mev(perf_dir / "mass_bins.csv", scale_from_csv)
                if edges_50 is None:
                    edges_50 = e50
                elif not np.allclose(edges_50, e50, atol=1e-12, rtol=0):
                    raise ValueError(f"Mismatched mass bin edges in {perf_dir}")
                sig_means[s] = m50

            assert edges_50 is not None
            paper_closure_max_diff = None
            paper_signal_retention = None
            if scen_key == "9x275_tagged_L2p5":
                with MASS_REFERENCE.open(newline="") as f:
                    ref_rows = list(csv.DictReader(f))
                diffs = []
                paper_signal_retention = {}
                for s in STATES:
                    ref_s = np.array([float(r[f"expected_{s}"]) for r in ref_rows], dtype=float)
                    diffs.append(float(np.max(np.abs(sig_means[s] - ref_s))))
                    ref_tot = float(ref_s.sum())
                    paper_signal_retention[s] = (
                        float(sig_means[s].sum()) / ref_tot if ref_tot > 0 else None
                    )
                paper_closure_max_diff = max(diffs)
                if paper_closure_max_diff > 1e-8 and not allow_modified_signal:
                    raise ValueError(
                        f"9x275 tagged signal histogram differs from paper Figure 28 reference by {paper_closure_max_diff}"
                    )

            bh_25 = np.asarray(bh_projections[scen_key]["bh_expected"], dtype=float)
            bh_50_nom = bh_25.reshape(-1, 2).sum(axis=1)
            bh_mc_err_50 = (
                np.sqrt(
                    (np.asarray(bh_projections[scen_key]["bh_template_mc_error"], dtype=float) ** 2)
                    .reshape(-1, 2)
                    .sum(axis=1)
                )
            )

            sig_only = _signal_only_fit_and_intervals(edges_50, sig_means, calibrations, lumi)

            by_scale: dict[str, Any] = {}
            for bh_scale, scale_tag in ((1.0, "bh_1p0x"), (0.5, "bh_0p5x")):
                bh_scaled = bh_50_nom * bh_scale
                bh_var_scaled = (bh_mc_err_50 * bh_scale) ** 2
                models_out = {}
                for bmodel in BACKGROUND_MODELS:
                    models_out[bmodel] = fit_and_profile_mass_bh(
                        edges_50,
                        sig_means,
                        calibrations,
                        bh_scaled,
                        luminosity_invfb=lumi,
                        background_model=bmodel,
                        float_common_shape=True,
                        profile_intervals=True,
                        bh_mc_variance=bh_var_scaled,
                    )
                run_toys_here = (bh_scale == 1.0) or (
                    scen_key in ("9x275_tagged_L2p5", "9x130_tagged_L1")
                )
                toys_out = None
                if run_toys_here and mass_toys > 0:
                    bh_smooth_truth = np.asarray(
                        models_out["exp_quadratic"]["fitted_components"]["background"],
                        dtype=float,
                    )
                    toys_out = run_mass_fit_toys(
                        edges_50,
                        sig_means,
                        calibrations,
                        bh_smooth_truth,
                        background_model="exp_quadratic",
                        float_common_shape=True,
                        n_toys=mass_toys,
                        seed=20261211 + int(round(10 * lumi)) + (0 if bh_scale == 1.0 else 500),
                    )
                by_scale[scale_tag] = {
                    "bh_scale": bh_scale,
                    "bh_expected_50MeV": bh_scaled.tolist(),
                    "bh_mc_error_50MeV": (bh_mc_err_50 * bh_scale).tolist(),
                    "bh_expected_total": float(bh_scaled.sum()),
                    "models": models_out,
                    "exp_quadratic_toys": toys_out,
                }

            cal_shapes = {
                s: {n: float(calibrations[s]["parameters"][n]["value"]) for n in SHAPE_NAMES}
                for s in STATES
            }
            mass_results[scen_key] = {
                "scenario": scen_key,
                "energy": energy,
                "selection": selection,
                "luminosity_invfb": lumi,
                "edges_50MeV_GeV": edges_50.tolist(),
                "expected_signal_50MeV": {s: sig_means[s].tolist() for s in STATES},
                "expected_signal_totals": {s: float(sig_means[s].sum()) for s in STATES},
                "upstream_dscb_shapes": cal_shapes,
                "paper_reference_closure_max_abs_diff": paper_closure_max_diff,
                "signal_retention_vs_paper_reference": paper_signal_retention,
                "signal_only_baseline": sig_only,
                "signal_plus_bh": by_scale,
            }
            s1_nom = by_scale["bh_1p0x"]["models"]["exp_quadratic"]["intervals"]["states"]["1S"]["fitted_yield"]
            lo_str = "None" if s1_nom["lower"] is None else f"{s1_nom['lower']:.1f}"
            hi_str = "None" if s1_nom["upper"] is None else f"{s1_nom['upper']:.1f}"
            print(
                f"  - {scen_key}: S_tot=({sig_means['1S'].sum():.1f}, {sig_means['2S'].sum():.1f}, {sig_means['3S'].sum():.1f}), "
                f"BH_8_12={bh_50_nom.sum():.1f}, N_1S_fit={s1_nom['value']:.1f} [{lo_str}, {hi_str}]",
                flush=True,
            )

        mass_out_path.write_text(json.dumps(mass_results, indent=2, allow_nan=False) + "\n")

    bh_npz_paths = {
        "9x130": {
            "hminus": bh_candidates_dir / "9x130_hminus.npz",
            "hplus": bh_candidates_dir / "9x130_hplus.npz",
        },
        "9x275": {
            "hminus": bh_candidates_dir / "9x275-hiacc_hminus.npz",
            "hplus": bh_candidates_dir / "9x275-hiacc_hplus.npz",
        },
    }
    signal_norm_roots = {
        "9x275": {
            s: run_map["9x275_tagged"][s] / "inputs/9x275_normalized.root" for s in STATES
        },
        "9x130": {
            s: run_map["9x130_tagged"][s] / "inputs/9x130_normalized.root" for s in STATES
        },
    }

    # ------------------------------------------------------------------
    # 3. Background-aware differential reoptimization & unfolding
    # ------------------------------------------------------------------
    if "differential" in active:
        print("[3/4] Running background-aware differential reoptimization (pT^2, |t|, W, y)...", flush=True)
        cfg_275 = json.loads(REOPT_9X275_CFG.read_text())
        cfg_130 = json.loads(REOPT_9X130_CFG.read_text())
        all4 = ("pt2", "abs_t_via_pt2", "w", "y")
        slopes2 = ("pt2", "abs_t_via_pt2")

        diff_runs_spec = [
            # 9x275 tagged at 2.5 fb^-1 (Paper configuration)
            ("9x275_L2p5_win2sig_bh1p0", "9x275", cfg_275, 2.5, 2.0, 1.0, diff_toys_primary, all4),
            ("9x275_L2p5_win3sig_bh1p0", "9x275", cfg_275, 2.5, 3.0, 1.0, diff_toys_primary, all4),
            ("9x275_L2p5_win2sig_bh0p5", "9x275", cfg_275, 2.5, 2.0, 0.5, diff_toys_secondary, all4),
            ("9x275_L2p5_win3sig_bh0p5", "9x275", cfg_275, 2.5, 3.0, 0.5, diff_toys_secondary, slopes2),
            ("9x275_L2p5_win2sig_bh0p0", "9x275", cfg_275, 2.5, 2.0, 0.0, diff_toys_secondary, all4),
            ("9x275_L2p5_win3sig_bh0p0", "9x275", cfg_275, 2.5, 3.0, 0.0, diff_toys_secondary, all4),
            # 9x130 tagged at 1.0 fb^-1
            ("9x130_L1_win2sig_bh1p0", "9x130", cfg_130, 1.0, 2.0, 1.0, diff_toys_primary, all4),
            ("9x130_L1_win3sig_bh1p0", "9x130", cfg_130, 1.0, 3.0, 1.0, diff_toys_primary, all4),
            ("9x130_L1_win2sig_bh0p5", "9x130", cfg_130, 1.0, 2.0, 0.5, diff_toys_secondary, slopes2),
            ("9x130_L1_win3sig_bh0p5", "9x130", cfg_130, 1.0, 3.0, 0.5, diff_toys_secondary, slopes2),
            ("9x130_L1_win3sig_bh0p0", "9x130", cfg_130, 1.0, 3.0, 0.0, diff_toys_secondary, slopes2),
            # 9x130 tagged at 10.0 fb^-1
            ("9x130_L10_win2sig_bh1p0", "9x130", cfg_130, 10.0, 2.0, 1.0, diff_toys_primary, all4),
            ("9x130_L10_win3sig_bh1p0", "9x130", cfg_130, 10.0, 3.0, 1.0, diff_toys_primary, all4),
            ("9x130_L10_win2sig_bh0p5", "9x130", cfg_130, 10.0, 2.0, 0.5, diff_toys_secondary, slopes2),
            ("9x130_L10_win3sig_bh0p5", "9x130", cfg_130, 10.0, 3.0, 0.5, diff_toys_secondary, slopes2),
            ("9x130_L10_win2sig_bh0p0", "9x130", cfg_130, 10.0, 2.0, 0.0, diff_toys_secondary, slopes2),
            ("9x130_L10_win3sig_bh0p0", "9x130", cfg_130, 10.0, 3.0, 0.0, diff_toys_secondary, slopes2),
        ]

        cache_dir = work_out_dir / "diff_cache"
        selected_specs = [
            sp for sp in diff_runs_spec if (diff_prefix is None or sp[0].startswith(diff_prefix))
        ]
        tasks = [
            (
                run_key,
                energy,
                base_cfg,
                lumi,
                win_sig,
                bh_scale,
                n_toys,
                obs_tuple,
                signal_norm_roots[energy],
                bh_npz_paths[energy],
                benchmark["samples"][energy],
                cache_dir / f"{run_key}.json",
            )
            for run_key, energy, base_cfg, lumi, win_sig, bh_scale, n_toys, obs_tuple in selected_specs
        ]

        results_by_key: dict[str, Any] = {}
        if int(diff_workers) > 1 and len(tasks) > 1:
            ctx = multiprocessing.get_context("spawn")
            with concurrent.futures.ProcessPoolExecutor(
                max_workers=int(diff_workers), mp_context=ctx
            ) as pool:
                futs = [pool.submit(_execute_one_diff_run, t) for t in tasks]
                for fut in concurrent.futures.as_completed(futs):
                    rk, rec, dt, from_cache = fut.result()
                    results_by_key[rk] = rec
                    b1s = rec["cases"]["1S"]["pt2"].get("physics_summary", {}).get("b_slope_GeVminus2")
                    st1s = rec["cases"]["1S"]["pt2"].get("overall_status")
                    tag_c = "cached" if from_cache else f"{dt:.1f}s"
                    print(f"  - {rk} ({tag_c}): 1S pt2 status={st1s}, b={b1s}", flush=True)
        else:
            for t in tasks:
                rk, rec, dt, from_cache = _execute_one_diff_run(t)
                results_by_key[rk] = rec
                b1s = rec["cases"]["1S"]["pt2"].get("physics_summary", {}).get("b_slope_GeVminus2")
                st1s = rec["cases"]["1S"]["pt2"].get("overall_status")
                tag_c = "cached" if from_cache else f"{dt:.1f}s"
                print(f"  - {rk} ({tag_c}): 1S pt2 status={st1s}, b={b1s}", flush=True)

        # Assemble all available cached runs in canonical diff_runs_spec order
        paper_diff_ref = json.loads(PAPER_DIFF_AUDIT.read_text())
        diff_compact_runs: dict[str, Any] = {}
        flat_csv_rows: list[dict[str, Any]] = []
        for sp in diff_runs_spec:
            rk = sp[0]
            cfile = cache_dir / f"{rk}.json"
            if rk in results_by_key:
                rec = results_by_key[rk]
            elif cfile.is_file():
                rec = json.loads(cfile.read_text())
            else:
                continue
            diff_compact_runs[rk] = rec
            for row in rec["summary"]:
                flat_csv_rows.append(
                    {
                        "run_key": rk,
                        "energy": rec["energy"],
                        "lumi_invfb": rec["target_lumi_invfb"],
                        "mass_window_sigma": row["reco_mass_window_sigma"],
                        "bh_scale": row["bh_scale"],
                        "state": row["state"],
                        "observable": row["observable"],
                        "overall_status": row["overall_status"],
                        "n_bins": row["n_bins"],
                        "signal_reco_in_fit": f"{row['signal_reco_in_fit']:.4f}",
                        "bh_reco_in_fit": f"{row['bh_reco_in_fit']:.4f}",
                        "cross_state_reco_in_fit": f"{row['cross_state_reco_in_fit']:.4f}",
                        "b_slope": "" if row["b_slope"] is None else f"{row['b_slope']:.6f}",
                        "b_low": "" if row["b_low"] is None else f"{row['b_low']:.6f}",
                        "b_high": "" if row["b_high"] is None else f"{row['b_high']:.6f}",
                        "failed_checks": ";".join(row.get("failed_checks", [])),
                    }
                )

        if diff_compact_runs:
            diff_out_path.write_text(
                json.dumps(
                    {
                        "slope_references": paper_diff_ref["slope_references"],
                        "paper_signal_only_reference_slopes": paper_diff_ref["slope_fits"],
                        "runs": diff_compact_runs,
                    },
                    indent=2,
                    allow_nan=False,
                )
                + "\n"
            )
            with diff_csv_path.open("w", newline="") as f:
                writer = csv.DictWriter(f, fieldnames=list(flat_csv_rows[0].keys()))
                writer.writeheader()
                writer.writerows(flat_csv_rows)

    # ------------------------------------------------------------------
    # 4. Inclusive 10 fb^-1 two-energy (9x130 vs 9x275) AN Figs. 10–12
    # ------------------------------------------------------------------
    if "two-energy" in active:
        print("[4/4] Computing inclusive 10 fb^-1 two-energy (9x130 vs 9x275) Signal+BH distributions...", flush=True)
        bh_cands = {
            e: {h: load_bh_candidates(p) for h, p in bh_npz_paths[e].items()}
            for e in ("9x130", "9x275")
        }
        two_energy_1p0 = compare_two_energies_inclusive_bh(
            signal_norm_roots,
            bh_cands,
            benchmark,
            luminosity_invfb=10.0,
            bh_scale=1.0,
        )
        two_energy_0p5 = compare_two_energies_inclusive_bh(
            signal_norm_roots,
            bh_cands,
            benchmark,
            luminosity_invfb=10.0,
            bh_scale=0.5,
        )
        two_energy_path.write_text(
            json.dumps(
                {
                    "bh_1p0x": two_energy_1p0,
                    "bh_0p5x": {
                        "bh_scale": 0.5,
                        "luminosity_invfb": 10.0,
                        "yield_summary": two_energy_0p5["yield_summary"],
                        "quarkonium_full_8_12_GeV": two_energy_0p5["panels"]["full_8_12_GeV"]["quarkonium"],
                        "quarkonium_upsilon_1S_pm_2sigma": two_energy_0p5["panels"]["upsilon_1S_pm_2sigma"]["quarkonium"],
                    },
                },
                indent=2,
                allow_nan=False,
            )
            + "\n"
        )

    print(f"Selected Signal+BH stages ({sorted(active)}) finished in {time.time() - t_start:.1f}s.", flush=True)
    return {
        "bh_continuum_summary": bh_summary_path,
        "mass_fits_with_bh": mass_out_path,
        "differential_with_bh": diff_out_path,
        "differential_with_bh_csv": diff_csv_path,
        "two_energy_inclusive_bh": two_energy_path,
    }


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--tagged-workspace",
        type=Path,
        default=REPO / "work/workspaces/tagged-rematch",
    )
    p.add_argument(
        "--inclusive-workspace",
        type=Path,
        default=REPO / "work/workspaces/inclusive-rematch",
    )
    p.add_argument("--bh-templates-dir", type=Path, default=REPO / "analysis/data/bh_full")
    p.add_argument("--bh-candidates-dir", type=Path, default=REPO / "work/bh_full_candidates")
    p.add_argument("--results-dir", type=Path, default=REPO / "analysis/data/bh_yee_results")
    p.add_argument("--work-out-dir", type=Path, default=REPO / "work/bh_yee_full")
    p.add_argument("--mass-toys", type=int, default=400)
    p.add_argument("--diff-toys-primary", type=int, default=400)
    p.add_argument("--diff-toys-secondary", type=int, default=400)
    p.add_argument("--diff-prefix", type=str, default=None)
    p.add_argument("--diff-workers", type=int, default=2)
    p.add_argument(
        "--allow-modified-signal",
        action="store_true",
        help="Allow modified/fiducial/descoped signal histograms and record retention vs paper Figure 28 reference",
    )
    p.add_argument(
        "--stages",
        nargs="+",
        choices=("all", "projections", "mass", "differential", "two-energy"),
        default=["all"],
    )
    args = p.parse_args(argv)

    run_all(
        tagged_ws=args.tagged_workspace,
        inclusive_ws=args.inclusive_workspace,
        bh_templates_dir=args.bh_templates_dir,
        bh_candidates_dir=args.bh_candidates_dir,
        results_dir=args.results_dir,
        work_out_dir=args.work_out_dir,
        mass_toys=args.mass_toys,
        diff_toys_primary=args.diff_toys_primary,
        diff_toys_secondary=args.diff_toys_secondary,
        stages=tuple(args.stages),
        diff_prefix=args.diff_prefix,
        diff_workers=args.diff_workers,
        allow_modified_signal=args.allow_modified_signal,
    )


if __name__ == "__main__":
    main()
