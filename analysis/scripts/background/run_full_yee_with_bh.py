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
import uproot

REPO = Path(__file__).resolve().parents[3]
for sub in ("", "analysis/scripts", "analysis/scripts/background", "plotting"):
    p = str(REPO / sub) if sub else str(REPO)
    if p not in sys.path:
        sys.path.insert(0, p)

from differential_bh import load_bh_candidates, run_differential_with_bh
from mass_fit_bh import BACKGROUND_MODELS, STATES, fit_and_profile_mass_bh, run_mass_fit_toys
from production.bh_template import selection_bins
from project_bh import (
    MASS_EDGES,
    MASS_REFERENCE,
    core_windows,
    inspect_template,
    project as project_bh_templates,
    weighted_efficiency,
)
from two_energy_bh import compare_two_energies_inclusive_bh
from upsilon_esr.differential import exponential_bin_average
from upsilon_esr.mass_fit_intervals import compute_mass_fit_intervals
from upsilon_esr.reconstruction import MASSES as UPSILON_MASSES, SHAPE_NAMES, fit_combined_mass
from analysis.scripts.background.verify_bh_qed_benchmark import fold_pauli_q2_composition
from analysis.scripts.background.w_bh import ratio_covariance


BENCHMARK_PATH = REPO / "analysis/config/bh_generator_benchmark.json"
QED_VALIDATION_PATH = REPO / "analysis/data/bh_pilot/qed_literature_validation.json"
DIFF_CODE_PATH = REPO / "analysis/scripts/background/differential_bh.py"
REOPT_9X275_CFG = REPO / "analysis/config/reoptimization_9x275_wy.json"
REOPT_9X130_CFG = REPO / "extensions/reoptimization_9x130/reoptimization_9x130.json"
PAPER_DIFF_AUDIT = (
    REPO
    / "paper/figure28_inputs/paper_figures/spectra/differential/upsilon_es_differential_audit.json"
)
SIGNAL_Q2_CUTS = {"1S": 1.0, "2S": 0.01, "3S": 0.01}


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


def _rebinned_50mev_bh_moments(
    template_paths: list[Path],
    rates_e: dict[str, Any],
    lumi: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Rebin BH templates to 50 MeV per helicity first and compute exact variance & covariance."""
    exp50 = np.zeros(80, dtype=float)
    var50 = np.zeros(80, dtype=float)
    cov50 = np.zeros((80, 80), dtype=float)
    for p in template_paths:
        tpl = json.loads(p.read_text())
        h = tpl["helicity"]
        eff50, v50 = weighted_efficiency(tpl, rebin=2)
        s50 = np.asarray(tpl["sumw_bins"], dtype=float).reshape(-1, 2).sum(axis=1)
        s2_50 = np.asarray(tpl["sumw2_bins"], dtype=float).reshape(-1, 2).sum(axis=1)
        G = float(tpl["generated_sumw"])
        Vg = float(tpl["generated_sumw2"])
        cov_h = ratio_covariance(s50, s2_50, G, Vg)
        np.fill_diagonal(cov_h, v50)
        scale = 0.5 * float(lumi) * 1000.0 * float(rates_e[h]["cross_section_pb"])
        exp50 += scale * eff50
        var50 += (scale ** 2) * v50
        cov50 += (scale ** 2) * cov_h
    return exp50, np.sqrt(np.maximum(0.0, var50)), cov50


def _disjoint_half_50mev_bh_moments(
    template_paths: list[Path],
    bh_npz_paths_e: dict[str, Path],
    rates_e: dict[str, Any],
    lumi: float,
    setting: str,
    sel_mode: str,
) -> dict[str, tuple[np.ndarray, np.ndarray]] | None:
    """Split each helicity into 500 even vs 500 odd chunks with separate generated denominators."""
    if not all(Path(p).is_file() for p in [*template_paths, *bh_npz_paths_e.values()]):
        return None
    edges_50 = MASS_EDGES[::2]
    halves = {
        0: [np.zeros(80, dtype=float), np.zeros(80, dtype=float)],
        1: [np.zeros(80, dtype=float), np.zeros(80, dtype=float)],
    }
    tpl_by_h = {json.loads(p.read_text())["helicity"]: json.loads(p.read_text()) for p in template_paths}
    for h in ("hminus", "hplus"):
        tpl = tpl_by_h[h]
        by_id = inspect_template(tpl)
        cands = load_bh_candidates(bh_npz_paths_e[h])
        cidx = np.asarray(cands["chunk_index"], dtype=np.int64)
        bins_25 = selection_bins(
            cands["reco_mass"],
            cands["reco_W"],
            cands["sigma_epz"],
            cands["tagged"].astype(bool),
            setting,
            sel_mode,
        )
        sel = bins_25 >= 0
        fw = np.asarray(cands["foam_weight"], dtype=float)
        fw2 = np.asarray(cands.get("foam_weight_sq", fw ** 2), dtype=float)
        m_arr = np.asarray(cands["reco_mass"], dtype=float)
        scale = 0.5 * float(lumi) * 1000.0 * float(rates_e[h]["cross_section_pb"])
        for parity in (0, 1):
            G_p = sum(float(c["generated_sumw"]) for idx, c in by_id.items() if idx % 2 == parity)
            Vg_p = sum(float(c["generated_sumw2"]) for idx, c in by_id.items() if idx % 2 == parity)
            if G_p <= 0:
                return None
            m_p = sel & ((cidx % 2) == parity)
            s50, _ = np.histogram(m_arr[m_p], bins=edges_50, weights=fw[m_p])
            v50, _ = np.histogram(m_arr[m_p], bins=edges_50, weights=fw2[m_p])
            f_p = s50 / G_p
            var_f = ((1.0 - f_p) ** 2 * v50 + (f_p ** 2) * np.maximum(0.0, Vg_p - v50)) / (G_p ** 2)
            halves[parity][0] += scale * f_p
            halves[parity][1] += (scale ** 2) * var_f
    return {
        "even": (halves[0][0], halves[0][1]),
        "odd": (halves[1][0], halves[1][1]),
    }


def _override_figure28_with_workspace_signal(
    proj: dict[str, Any],
    template_paths: list[Path],
    run_map_275_tagged: dict[str, Path],
    lumi: float,
) -> None:
    """Ensure filtered/modified projections compare Figure 28 BH against matching filtered signal."""
    if "figure28" not in proj:
        return
    sig_50 = {}
    src_paths = []
    for s in STATES:
        csv_p = run_map_275_tagged[s] / "performance/9x275/mass_bins.csv"
        if not csv_p.is_file():
            return
        _, m50 = _load_mass_bins_50mev(csv_p, float(lumi) / 2.5)
        sig_50[s] = m50
        src_paths.append(csv_p)

    bh_50 = np.asarray(proj["bh_expected"], dtype=float).reshape(-1, 2).sum(axis=1)
    comp = {s: sig_50[s].tolist() for s in STATES}
    comp["bh_expected"] = bh_50.tolist()
    comp["signal_plus_bh_expected"] = (
        np.sum([sig_50[s] for s in STATES], axis=0) + bh_50
    ).tolist()
    comp["convention"] = "expected selected events per 50 MeV"
    comp["mass_edges_GeV"] = MASS_EDGES[::2].tolist()
    h_sig = hashlib.sha256()
    for p in src_paths:
        h_sig.update(p.read_bytes())
    comp["signal_source"] = "workspace_matching_selection:9x275_tagged/mass_bins.csv"
    comp["signal_source_sha256"] = h_sig.hexdigest()
    comp["two_core_width_windows"] = core_windows(comp)

    templates = [json.loads(p.read_text()) for p in template_paths]
    comp_var = np.zeros(len(bh_50), dtype=float)
    for tpl in templates:
        _, v50 = weighted_efficiency(tpl, rebin=2)
        sc = 500.0 * float(lumi) * float(proj["components"][tpl["helicity"]]["sigma_pb"])
        comp_var += (sc ** 2) * v50
    comp["bh_template_mc_error"] = np.sqrt(comp_var).tolist()
    for window in comp["two_core_width_windows"].values():
        low, high = window["mass_GeV"]
        mask = (MASS_EDGES[:-1] >= low) & (MASS_EDGES[1:] <= high)
        variance = 0.0
        for tpl in templates:
            _, var = weighted_efficiency(tpl, rebin=int(mask.sum()), bins=mask)
            sc = 500.0 * float(lumi) * float(proj["components"][tpl["helicity"]]["sigma_pb"])
            variance += (sc ** 2) * float(var.item())
        window["bh_template_mc_error"] = float(np.sqrt(variance))
    proj["figure28"] = comp


def _compute_q2_composition_and_pauli_audit(
    bh_candidates_dir: Path,
    benchmark: dict[str, Any],
) -> dict[str, Any] | None:
    """Compute weighted reco_Q2 composition after actual selections and fold Pauli exchange slices."""
    if not QED_VALIDATION_PATH.is_file():
        return None
    qed_ref = json.loads(QED_VALIDATION_PATH.read_text())
    excl_slices = qed_ref["identical_electron_pauli_checks_fiducial"]["exclusive_q2_slices"]
    out: dict[str, Any] = {}
    for energy, setting, lumi_tag in (("9x275", "9x275-hiacc", 2.5), ("9x130", "9x130", 10.0)):
        npzs = {h: bh_candidates_dir / f"{setting}_{h}.npz" for h in ("hminus", "hplus")}
        if not all(p.is_file() for p in npzs.values()):
            return None
        cands = {h: load_bh_candidates(p) for h, p in npzs.items()}
        out[energy] = {}
        for sel_mode, sel_short, lumi in (
            ("proton-tagged", "tagged", lumi_tag),
            ("inclusive", "inclusive", 10.0),
        ):
            w_slices = np.zeros(4, dtype=float)
            scat_det_hi = 0.0
            tot_hi = 0.0
            for h in ("hminus", "hplus"):
                c = cands[h]
                bins = selection_bins(
                    c["reco_mass"],
                    c["reco_W"],
                    c["sigma_epz"],
                    c["tagged"].astype(bool),
                    setting,
                    sel_mode,
                )
                sel = bins >= 0
                G = float(np.sum(c["generated_sumw"]))
                scale = 0.5 * float(lumi) * 1000.0 * float(benchmark["samples"][energy][h]["cross_section_pb"])
                ev_w = np.asarray(c["foam_weight"][sel], dtype=float) * (scale / G)
                q2 = np.asarray(c["reco_Q2"][sel], dtype=float)
                se = np.asarray(c["reco_scat_eMinus_E"][sel], dtype=float)
                m0 = np.isfinite(q2) & (q2 >= 0.0) & (q2 < 0.05)
                m1 = np.isfinite(q2) & (q2 >= 0.05) & (q2 < 1.0)
                m2 = np.isfinite(q2) & (q2 >= 1.0) & (q2 < 10.0)
                m3 = ~(m0 | m1 | m2)
                w_slices[0] += float(ev_w[m0].sum())
                w_slices[1] += float(ev_w[m1].sum())
                w_slices[2] += float(ev_w[m2].sum())
                w_slices[3] += float(ev_w[m3].sum())
                hi_mask = m2 | m3
                tot_hi += float(ev_w[hi_mask].sum())
                scat_det_hi += float(ev_w[hi_mask & np.isfinite(se) & (se > 0.0)].sum())

            w_tot = max(float(w_slices.sum()), 1e-30)
            frac_dict = {
                "q2_lt_0p05": float(w_slices[0] / w_tot),
                "q2_0p05_to_1p0": float(w_slices[1] / w_tot),
                "q2_1p0_to_10p0": float(w_slices[2] / w_tot),
                "q2_gt_10p0": float(w_slices[3] / w_tot),
            }
            # Fold both: (1) full unordered central-electron upper bound across Q^2 < 10, and
            # (2) Q^2 < 1 photoproduction core where backward scattered e- does not enter central assignment.
            folded_upper = fold_pauli_q2_composition(frac_dict, excl_slices, energy)
            core_weights = {
                "q2_lt_0p05": frac_dict["q2_lt_0p05"],
                "q2_0p05_to_1p0": frac_dict["q2_0p05_to_1p0"],
                "q2_1p0_to_10p0": 0.0,
                "q2_gt_10p0": 0.0,
            }
            folded_core_q2_lt_1 = fold_pauli_q2_composition(core_weights, excl_slices, energy)
            out[energy][sel_short] = {
                "luminosity_invfb": lumi,
                "total_expected_8_12_GeV": float(w_tot),
                "weighted_reco_q2_fractions": frac_dict,
                "fraction_reco_q2_lt_1_GeV2": float(frac_dict["q2_lt_0p05"] + frac_dict["q2_0p05_to_1p0"]),
                "fraction_scattered_electron_detected_when_reco_q2_ge_1": (
                    float(scat_det_hi / tot_hi) if tot_hi > 0 else 0.0
                ),
                "pauli_folded_q2_lt_1_core": folded_core_q2_lt_1,
                "pauli_folded_unordered_upper_bound_all_q2": folded_upper,
                "modeling_note": (
                    "1.0x is kept as the working benchmark: 84%-88% of selected BH events have reco_Q2 < 1 GeV^2 "
                    "(where Pauli antisymmetrization shifts the rate by only +1.6% to +2.1%), while the remaining "
                    "12%-16% have reco_Q2 in [1, 10) GeV^2 with a detected backward scattered electron; "
                    "unordered truth folding sets an upper bound on unmodeled t-channel exchange, which is "
                    "partially suppressed by experimental electron assignment and absorbed by floating N_bkg in sideband mass fits."
                ),
            }
    return out


def _compute_zeus_upsilon_window_cutflow(
    signal_norm_roots: dict[str, dict[str, Path]],
    bh_candidates_dir: Path,
    benchmark: dict[str, Any],
) -> dict[str, Any] | None:
    """Executable component-by-component cut flow in the ZEUS 9.0-10.7 GeV Upsilon mass window."""
    for energy, setting in (("9x275", "9x275-hiacc"), ("9x130", "9x130")):
        for s in STATES:
            if not signal_norm_roots[energy][s].is_file():
                return None
        for h in ("hminus", "hplus"):
            if not (bh_candidates_dir / f"{setting}_{h}.npz").is_file():
                return None

    sig_arrays: dict[str, dict[str, dict[str, Any]]] = {}
    for energy in ("9x275", "9x130"):
        sig_arrays[energy] = {}
        for s in STATES:
            rp = signal_norm_roots[energy][s]
            with uproot.open(rp) as f:
                norm = json.loads(str(f["framework_normalization"]))
                arr = f["UpsilonTree"].arrays(
                    [
                        "weight",
                        "true_mass",
                        "true_Q2",
                        "true_W",
                        "reco_mass",
                        "reco_W",
                        "sigma_epz",
                        "reco_Q2",
                        "reco_topology",
                        "reco_tagged_proton_p",
                        "reco_ePlus_pT",
                        "reco_ePlus_eta",
                        "reco_decay_eMinus_pT",
                        "reco_decay_eMinus_eta",
                    ],
                    library="np",
                )
            sig_arrays[energy][s] = {"norm": norm, "arrays": arr}

    bh_cands = {
        energy: {
            h: load_bh_candidates(bh_candidates_dir / f"{setting}_{h}.npz")
            for h in ("hminus", "hplus")
        }
        for energy, setting in (("9x275", "9x275-hiacc"), ("9x130", "9x130"))
    }

    cutflow_specs = [
        ("epic_9x275_zeus_like_inclusive_W60_100", "9x275", False, 10.0, 60.0, 100.0, 1.5, 1.5, 1.0),
        ("epic_9x275_zeus_like_inclusive_W20_100", "9x275", False, 10.0, 20.0, 100.0, 1.5, 1.5, 1.0),
        ("epic_9x130_zeus_like_inclusive_W20_70", "9x130", False, 10.0, 20.0, 70.0, 1.5, 1.5, 1.0),
        ("epic_9x275_nominal_tagged_W20_100", "9x275", True, 2.5, 20.0, 100.0, 1.8, 2.8, None),
        ("epic_9x130_nominal_tagged_W20_70", "9x130", True, 10.0, 20.0, 70.0, 1.8, 2.8, None),
    ]

    selections_out: dict[str, Any] = {}
    for key, energy, tagged_req, lumi, w_lo, w_hi, pt_min, deta_max, reco_q2_max in cutflow_specs:
        w_truth_hi = 100.0 if energy == "9x275" else 70.0
        sig_comp: dict[str, Any] = {}
        s_tot = 0.0
        s_var = 0.0
        for s in STATES:
            meta = sig_arrays[energy][s]["norm"]
            arr = sig_arrays[energy][s]["arrays"]
            lumi_src = float(meta["luminosity_invfb"])
            scale = float(lumi) / lumi_src
            deta = np.abs(arr["reco_ePlus_eta"] - arr["reco_decay_eMinus_eta"])
            sel = (
                np.isfinite(arr["true_mass"])
                & (np.abs(arr["true_mass"] - UPSILON_MASSES[s]) <= 0.2)
                & (arr["true_Q2"] >= 0.0)
                & (arr["true_Q2"] <= SIGNAL_Q2_CUTS[s])
                & np.isfinite(arr["reco_mass"])
                & (arr["reco_mass"] >= 9.0)
                & (arr["reco_mass"] <= 10.7)
                & np.isfinite(arr["reco_W"])
                & (arr["reco_W"] >= w_lo)
                & (arr["reco_W"] <= w_hi)
                & np.isfinite(arr["sigma_epz"])
                & (np.abs(arr["sigma_epz"] - 18.0) <= 1.8)
                & (arr["reco_ePlus_pT"] > pt_min)
                & (arr["reco_decay_eMinus_pT"] > pt_min)
                & (deta <= deta_max)
            )
            if reco_q2_max is not None:
                sel &= np.isfinite(arr["reco_Q2"]) & (arr["reco_Q2"] >= 0.0) & (arr["reco_Q2"] < reco_q2_max)
            if tagged_req:
                sel &= (
                    (arr["true_W"] >= 20.0)
                    & (arr["true_W"] <= w_truth_hi)
                    & np.isin(arr["reco_topology"], (1, 2))
                    & np.isfinite(arr["reco_tagged_proton_p"])
                    & (arr["reco_tagged_proton_p"] > 0.0)
                )
            ev_w = np.asarray(arr["weight"][sel], dtype=float) * scale
            y_s = float(ev_w.sum())
            v_s = float((ev_w ** 2).sum())
            n_gen = int(round(float(meta["generated_events_h_EventCount"])))
            sig_comp[s] = {
                "n_generated_h_EventCount": n_gen,
                "visible_cross_section_ee_fb": float(meta["cross_section_visible_ee_fb"]),
                "selected_mc_rows": int(sel.sum()),
                "acceptance_fraction": float(int(sel.sum()) / max(n_gen, 1)),
                "expected_events": y_s,
                "mc_stat_error_events": float(np.sqrt(v_s)),
            }
            s_tot += y_s
            s_var += v_s

        bh_comp: dict[str, Any] = {}
        b_tot = 0.0
        b_var = 0.0
        for h in ("hminus", "hplus"):
            c = bh_cands[energy][h]
            deta = np.abs(c["reco_ePlus_eta"] - c["reco_decay_eMinus_eta"])
            sel = (
                np.isfinite(c["reco_mass"])
                & (c["reco_mass"] >= 9.0)
                & (c["reco_mass"] <= 10.7)
                & np.isfinite(c["reco_W"])
                & (c["reco_W"] >= w_lo)
                & (c["reco_W"] <= w_hi)
                & np.isfinite(c["sigma_epz"])
                & (np.abs(c["sigma_epz"] - 18.0) <= 1.8)
                & (c["reco_ePlus_pT"] > pt_min)
                & (c["reco_decay_eMinus_pT"] > pt_min)
                & (deta <= deta_max)
            )
            if reco_q2_max is not None:
                sel &= np.isfinite(c["reco_Q2"]) & (c["reco_Q2"] >= 0.0) & (c["reco_Q2"] < reco_q2_max)
            if tagged_req:
                sel &= c["tagged"].astype(bool)
            G = float(np.sum(c["generated_sumw"]))
            Vg = float(np.sum(c["generated_sumw2"]))
            fw = np.asarray(c["foam_weight"][sel], dtype=float)
            fw2 = np.asarray(c.get("foam_weight_sq", c["foam_weight"] ** 2)[sel], dtype=float)
            s_w = float(fw.sum())
            v_w = float(fw2.sum())
            f_h = s_w / G
            var_f = ((1.0 - f_h) ** 2 * v_w + (f_h ** 2) * max(0.0, Vg - v_w)) / (G ** 2)
            xsec_pb = float(benchmark["samples"][energy][h]["cross_section_pb"])
            scale = 0.5 * float(lumi) * 1000.0 * xsec_pb
            y_h = scale * f_h
            var_h = (scale ** 2) * var_f
            bh_comp[h] = {
                "n_generated": int(np.sum(c["n_generated"])),
                "generated_sumw": G,
                "cross_section_pb": xsec_pb,
                "selected_mc_rows": int(sel.sum()),
                "selected_sumw": s_w,
                "weighted_acceptance_fraction": f_h,
                "expected_events_1p0x": y_h,
                "mc_stat_error_events_1p0x": float(np.sqrt(var_h)),
            }
            b_tot += y_h
            b_var += var_h

        s_1s = sig_comp["1S"]["expected_events"]
        ratio_all = b_tot / s_tot if s_tot > 0 else None
        ratio_all_mc_err = (
            float(
                ratio_all
                * np.sqrt(
                    (b_var / max(b_tot ** 2, 1e-30)) + (s_var / max(s_tot ** 2, 1e-30))
                )
            )
            if (ratio_all is not None and b_tot > 0 and s_tot > 0)
            else None
        )
        selections_out[key] = {
            "energy": energy,
            "proton_tagged": tagged_req,
            "luminosity_invfb": lumi,
            "cuts": {
                "reco_mass_GeV": [9.0, 10.7],
                "reco_W_GeV": [w_lo, w_hi],
                "sigma_epz_GeV": [16.2, 19.8],
                "min_daughter_pT_GeV": pt_min,
                "max_abs_deta_ee": deta_max,
                "max_reco_Q2_GeV2": reco_q2_max,
            },
            "signal_components": sig_comp,
            "bh_components": bh_comp,
            "signal_total_all_states": s_tot,
            "signal_total_mc_error": float(np.sqrt(s_var)),
            "bh_total_1p0x": b_tot,
            "bh_total_mc_error_1p0x": float(np.sqrt(b_var)),
            "bh_over_signal_all_states_1p0x": ratio_all,
            "bh_over_signal_all_states_mc_error_1p0x": ratio_all_mc_err,
            "bh_over_signal_all_states_0p5x": (0.5 * ratio_all) if ratio_all is not None else None,
            "bh_over_signal_1S_1p0x": (b_tot / s_1s) if s_1s > 0 else None,
        }

    return {
        "zeus_reference": {
            "paper": "ZEUS Collaboration, Phys. Lett. B 680 (2009) 4 (arXiv:0903.4205), Table 1",
            "channel_and_kinematics": "ep -> e mu+ mu- p (quasi-elastic untagged, 60 < W < 130 GeV, 9.0 <= M <= 10.7 GeV, pT > 1.5 GeV, |Delta eta| <= 1.5)",
            "observed_candidates_total": 159,
            "extracted_signal_all_states": 41.0,
            "extracted_signal_uncertainty": 13.0,
            "inferred_bh_background_anticorrelated": 118.0,
            "selected_yield_ratio_B_over_S_all_states": 118.0 / 41.0,
            "channel_comparison_caveat": (
                "Approximate cross-channel yield-ratio check: ZEUS measures dimuons at 60 < W < 130 GeV "
                "with a forward-calorimeter proton-dissociation veto (before the ~25% proton-dissociation "
                "subtraction) and normalizes BH in mass sidebands, whereas ePIC 9x275 evaluates dielectrons "
                "over the overlapping 60 < W < 100 GeV range using longitudinal E-pz exclusivity. "
                "Formal 9.30-sigma HERA exclusion of a universal 0.5x BH rescaling is established in "
                "analysis/data/bh_pilot/qed_literature_validation.json combining H1 elastic Table 5 (6.28 sigma), "
                "H1+ZEUS identical-electron ep -> e e+e- X Table 4 (6.57 sigma), and ZEUS N_tot=159 anti-correlated "
                "B = 159 - S consistency (1.97 sigma)."
            ),
        },
        "epic_executable_cutflows": selections_out,
    }


def _run_mass_toy_job(task: dict[str, Any]) -> tuple[str, dict[str, Any]]:
    return task["key"], run_mass_fit_toys(**task["kwargs"])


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


def _compact_coarse_unfolded(coarse: dict[str, Any], factors: np.ndarray | None = None) -> dict[str, Any]:
    truth_exp = (
        coarse.get("reference_truth")
        if coarse.get("reference_truth") is not None
        else coarse.get("truth_expected")
    )
    truth_phys = None
    if truth_exp is not None and factors is not None and len(truth_exp) == len(factors):
        truth_phys = (np.asarray(truth_exp, dtype=float) * factors).tolist()
    toy_bias = coarse.get("bias") if coarse.get("bias") is not None else coarse.get("toy_bias")
    std_bias = (
        coarse.get("bias_over_sd")
        if coarse.get("bias_over_sd") is not None
        else coarse.get("standardized_bias")
    )
    bound_frac = (
        coarse.get("boundary_fractions")
        if coarse.get("boundary_fractions") is not None
        else coarse.get("boundary_fraction")
    )
    fail_frac = (
        coarse.get("failed_fraction")
        if coarse.get("failed_fraction") is not None
        else coarse.get("failure_fraction")
    )
    return {
        "status": coarse.get("status"),
        "truth_expected": truth_exp,
        "truth_expected_physical": truth_phys,
        "fitted_truth": coarse.get("fitted_truth"),
        "asimov_deviance": coarse.get("asimov_deviance"),
        "toy_mean": coarse.get("toy_mean"),
        "toy_bias": toy_bias,
        "sampling_sd": coarse.get("sampling_sd"),
        "standardized_bias": std_bias,
        "boundary_fraction": bound_frac,
        "failure_fraction": fail_frac,
        "toy_lower": coarse.get("toy_lower"),
        "toy_upper": coarse.get("toy_upper"),
    }


def _compact_differential_case(entry: dict[str, Any]) -> dict[str, Any]:
    """Extract compact, deterministic, publication-complete records from a differential case."""
    if "inference" not in entry:
        return dict(entry)
    obs = entry["observable"]
    edges = entry["selected_edges"]
    bkg = entry["background_summary"]
    inf = entry["inference"]
    phys = copy.deepcopy(entry["physics_summary"]) if "copy" in globals() else json.loads(json.dumps(entry["physics_summary"]))
    scaling = entry["cross_section_scaling"]
    factors = np.asarray(scaling.get("factors", []), dtype=float)
    coarse = inf.get("coarse", {})
    truth_exp = (
        coarse.get("reference_truth")
        if coarse.get("reference_truth") is not None
        else coarse.get("truth_expected")
    )

    out: dict[str, Any] = {
        "state": entry["state"],
        "observable": obs,
        "overall_status": entry["overall_status"],
        "component_validation": entry.get("component_validation"),
        "inference_gates": inf.get("gates"),
        "additional_validation_gates": entry.get("additional_validation_gates"),
        "failed_checks": entry.get("failed_checks", []),
        "selected_edges": edges,
        "reco_edges": entry["reco_edges"],
        "fit_reco_indices": entry["fit_reco_indices"],
        "background_summary": bkg,
        "cross_section_scaling": scaling,
        "physics_summary": phys,
        "bh_normalization_stress": entry["bh_normalization_stress"],
    }
    if obs in ("pt2", "abs_t_via_pt2"):
        sl = inf.get("slope", {})
        cov = inf.get("coverage_summary", {})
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
                        "truth_mean": (
                            float(truth_exp[i] * factors[i])
                            if (truth_exp is not None and i < len(truth_exp) and i < len(factors))
                            else None
                        ),
                        "mean": None if pts[i] is None else float(pts[i]),
                        "lower": None if lo_pts[i] is None else float(lo_pts[i]),
                        "upper": None if hi_pts[i] is None else float(hi_pts[i]),
                        "fit_bin_average_pb_per_GeV2": float(bin_avg[i]),
                        "included_in_fit": True,
                    }
                )
        out["slope_inference"] = {
            "status": sl.get("status"),
            "gates": inf.get("gates"),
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
            "coarse_unfolded": _compact_coarse_unfolded(coarse, factors),
            "fit_bins_pb_per_GeV2": fit_bins,
        }
        if "fine_cell_check" in entry:
            out["fine_cell_check"] = {
                "fine_truth_step": entry["fine_cell_check"]["fine_truth_step"],
                "b": entry["fine_cell_check"]["fit"].get("b"),
                "status": entry["fine_cell_check"]["fit"].get("status"),
                "shift_over_nominal_halfwidth": entry["fine_cell_check"].get("shift_over_nominal_halfwidth"),
                "passes": entry["fine_cell_check"].get("passes"),
            }
        out["stress_shifts"] = [
            {
                "kind": st["kind"],
                "scale": st.get("scale"),
                "tilt_GeVminus2": st.get("tilt_GeVminus2"),
                "applicability": st.get("applicability", "APPLICABLE"),
                "stage_status": st.get("stage_status"),
                "closure_passes": st.get("closure_passes"),
                "slope_check_passes": st.get("slope_check_passes"),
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
        if truth_exp is not None and "points" in phys:
            for idx_p, pt in enumerate(phys["points"]):
                if idx_p < len(truth_exp) and idx_p < len(factors):
                    pt["truth_value"] = float(truth_exp[idx_p] * factors[idx_p])
        out["spectrum_inference"] = {
            "status": inf.get("status"),
            "gates": inf.get("gates"),
            "bin_intervals": inf.get("bin_intervals"),
            "bin_coverage": inf.get("bin_coverage"),
            "response_mc": inf.get("response_mc"),
            "coarse_unfolded": _compact_coarse_unfolded(coarse, factors),
        }
        out["stress_shifts"] = [
            {
                "kind": st["kind"],
                "scale": st.get("scale"),
                "tilt_dimensionless": st.get("tilt_dimensionless"),
                "applicability": st.get("applicability", "APPLICABLE"),
                "stage_status": st.get("stage_status"),
                "closure_passes": st.get("closure_passes"),
                "max_abs_pull": st.get("coarse_closure", {}).get("max_abs_pull"),
            }
            for st in entry.get("stress_tests", [])
        ]
    return out


def _diff_cache_fingerprint(
    run_key: str,
    energy: str,
    base_cfg: dict[str, Any],
    lumi: float,
    win_sig: float,
    bh_scale: float,
    n_toys: int,
    obs_tuple: tuple[str, ...],
    sig_roots_e: dict[str, Path],
    bh_npz_paths_e: dict[str, Path],
    rates_e: dict[str, Any],
) -> str | None:
    """Compute strict SHA-256 fingerprint over inputs, config, code, seed, observables, and toy count."""
    for p in [*sig_roots_e.values(), *bh_npz_paths_e.values()]:
        if not Path(p).is_file():
            return None
    manifest = {
        "schema_version": 2,
        "run_key": str(run_key),
        "energy": str(energy),
        "target_lumi_invfb": float(lumi),
        "reco_mass_window_sigma": float(win_sig),
        "bh_scale": float(bh_scale),
        "n_toys": int(n_toys),
        "observables": [str(o) for o in obs_tuple],
        "states": list(STATES),
        "proton_required": True,
        "seed": base_cfg.get("seed"),
        "normalized_config": base_cfg,
        "rates": rates_e,
        "code_sha256": {
            "run_full_yee_with_bh.py": _sha256(Path(__file__).resolve()),
            "differential_bh.py": _sha256(DIFF_CODE_PATH),
        },
        "signal_inputs_sha256": {
            str(k): _sha256(Path(v)) for k, v in sorted(sig_roots_e.items())
        },
        "bh_inputs_sha256": {
            str(k): _sha256(Path(v)) for k, v in sorted(bh_npz_paths_e.items())
        },
    }
    blob = json.dumps(manifest, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")
    return hashlib.sha256(blob).hexdigest()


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
    for label, mapping in (("signal", sig_roots_e), ("BH candidate", bh_npz_paths_e)):
        for k, p in mapping.items():
            if not Path(p).is_file():
                raise FileNotFoundError(f"Missing {label} input for {run_key} ({k}): {p}")

    expected_fp = _diff_cache_fingerprint(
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
    )
    assert expected_fp is not None
    if cache_file.is_file():
        try:
            cached = json.loads(cache_file.read_text())
            if cached.get("cache_fingerprint") == expected_fp:
                return run_key, cached, 0.0, True
        except (OSError, ValueError, KeyError, TypeError):
            pass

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
        "cache_fingerprint": expected_fp,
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
            if fig28 and allow_modified_signal:
                _override_figure28_with_workspace_signal(
                    proj, paths, run_map["9x275_tagged"], lumi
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

        q2_audit = _compute_q2_composition_and_pauli_audit(bh_candidates_dir, benchmark)
        zeus_cutflow = _compute_zeus_upsilon_window_cutflow(
            signal_norm_roots, bh_candidates_dir, benchmark
        )

        summary_payload: dict[str, Any] = {
            "benchmark_source": str(BENCHMARK_PATH.relative_to(REPO)),
            "benchmark_sha256": _sha256(BENCHMARK_PATH),
            "pilot_vs_full_tagged_comparison": pilot_comparisons,
            "projections": bh_projections,
        }
        if unfiltered_comparisons:
            summary_payload["unfiltered_vs_selected_comparison"] = unfiltered_comparisons
        if q2_audit is not None:
            summary_payload["q2_composition_and_pauli_exchange_audit"] = q2_audit
        if zeus_cutflow is not None:
            summary_payload["zeus_upsilon_window_cutflow_audit"] = zeus_cutflow
        bh_summary_path.write_text(
            json.dumps(summary_payload, indent=2, allow_nan=False) + "\n"
        )
    elif "mass" in active:
        bh_projections = json.loads(bh_summary_path.read_text())["projections"]
    else:
        bh_projections = {}

    # ------------------------------------------------------------------
    # 2. Simultaneous 3-state Upsilon + BH continuum mass fits & toys
    # ------------------------------------------------------------------
    if "mass" in active:
        print("[2/4] Running simultaneous 3-DSCB + BH continuum mass fits & Poisson toys...", flush=True)
        mass_scenarios = [
            ("9x275_tagged_L2p5", "9x275_tagged", "9x275", "9x275-hiacc", "proton-tagged", "tagged", 2.5, 1.0),
            ("9x130_tagged_L1", "9x130_tagged", "9x130", "9x130", "proton-tagged", "tagged", 1.0, 1.0),
            ("9x130_tagged_L10", "9x130_tagged", "9x130", "9x130", "proton-tagged", "tagged", 10.0, 10.0),
            ("9x275_inclusive_L10", "9x275_inclusive", "9x275", "9x275-hiacc", "inclusive", "inclusive", 10.0, 1.0),
            ("9x130_inclusive_L10", "9x130_inclusive", "9x130", "9x130", "inclusive", "inclusive", 10.0, 1.0),
        ]

        mass_results: dict[str, Any] = {}
        for scen_key, rkey, energy, setting, selection, sel_short, lumi, scale_from_csv in mass_scenarios:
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

            tpl_paths = [
                bh_templates_dir / f"{setting}_{sel_short}_hminus.json",
                bh_templates_dir / f"{setting}_{sel_short}_hplus.json",
            ]
            bh_50_nom, bh_mc_err_50, bh_mc_cov_50 = _rebinned_50mev_bh_moments(
                tpl_paths, benchmark["samples"][energy], lumi
            )
            disjoint_halves = (
                _disjoint_half_50mev_bh_moments(
                    tpl_paths,
                    bh_npz_paths[energy],
                    benchmark["samples"][energy],
                    lumi,
                    setting,
                    selection,
                )
                if mass_toys > 0
                else None
            )

            sig_only = _signal_only_fit_and_intervals(edges_50, sig_means, calibrations, lumi)

            by_scale: dict[str, Any] = {}
            for bh_scale, scale_tag in ((1.0, "bh_1p0x"), (0.5, "bh_0p5x")):
                bh_scaled = bh_50_nom * bh_scale
                bh_var_scaled = (bh_mc_err_50 * bh_scale) ** 2
                bh_cov_scaled = bh_mc_cov_50 * (bh_scale ** 2)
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
                        bh_mc_covariance=bh_cov_scaled,
                    )
                run_toys_here = (bh_scale == 1.0) or (
                    scen_key in ("9x275_tagged_L2p5", "9x130_tagged_L1")
                )
                toys_out = None
                alt_toys_out = None
                if run_toys_here and mass_toys > 0:
                    bh_smooth_truth = np.asarray(
                        models_out["exp_quadratic"]["fitted_components"]["background"],
                        dtype=float,
                    )
                    base_seed = 20261211 + int(round(10 * lumi)) + (0 if bh_scale == 1.0 else 500)
                    toy_tasks: list[dict[str, Any]] = [
                        {
                            "key": "primary",
                            "kwargs": {
                                "edges": edges_50,
                                "signal_means": sig_means,
                                "calibrations": calibrations,
                                "bh_expected": bh_smooth_truth,
                                "background_model": "exp_quadratic",
                                "float_common_shape": True,
                                "n_toys": mass_toys,
                                "seed": base_seed,
                                "bh_mc_variance": bh_var_scaled,
                                "fit_mc_bh_template": bh_scaled,
                            },
                        }
                    ]
                    if bh_scale == 1.0:
                        n_alt = min(int(mass_toys), 200)
                        bh_lin_truth = np.asarray(
                            models_out["exp_linear"]["fitted_components"]["background"],
                            dtype=float,
                        )
                        toy_tasks.extend(
                            [
                                {
                                    "key": "raw_weighted_template_generation",
                                    "kwargs": {
                                        "edges": edges_50,
                                        "signal_means": sig_means,
                                        "calibrations": calibrations,
                                        "bh_expected": bh_scaled,
                                        "background_model": "exp_quadratic",
                                        "float_common_shape": True,
                                        "n_toys": n_alt,
                                        "seed": base_seed + 1000,
                                        "bh_mc_variance": bh_var_scaled,
                                        "fit_mc_bh_template": bh_scaled,
                                    },
                                },
                                {
                                    "key": "exp_linear_continuum_generation",
                                    "kwargs": {
                                        "edges": edges_50,
                                        "signal_means": sig_means,
                                        "calibrations": calibrations,
                                        "bh_expected": bh_lin_truth,
                                        "background_model": "exp_quadratic",
                                        "float_common_shape": True,
                                        "n_toys": n_alt,
                                        "seed": base_seed + 2000,
                                        "bh_mc_variance": bh_var_scaled,
                                        "fit_mc_bh_template": bh_scaled,
                                    },
                                },
                            ]
                        )
                        if disjoint_halves is not None:
                            bh_even, var_even = disjoint_halves["even"]
                            bh_odd, var_odd = disjoint_halves["odd"]
                            toy_tasks.extend(
                                [
                                    {
                                        "key": "disjoint_even_gen_odd_cal",
                                        "kwargs": {
                                            "edges": edges_50,
                                            "signal_means": sig_means,
                                            "calibrations": calibrations,
                                            "bh_expected": bh_even * bh_scale,
                                            "background_model": "exp_quadratic",
                                            "float_common_shape": True,
                                            "n_toys": n_alt,
                                            "seed": base_seed + 3000,
                                            "bh_mc_variance": var_odd * (bh_scale ** 2),
                                            "fit_mc_bh_template": bh_odd * bh_scale,
                                        },
                                    },
                                    {
                                        "key": "disjoint_odd_gen_even_cal",
                                        "kwargs": {
                                            "edges": edges_50,
                                            "signal_means": sig_means,
                                            "calibrations": calibrations,
                                            "bh_expected": bh_odd * bh_scale,
                                            "background_model": "exp_quadratic",
                                            "float_common_shape": True,
                                            "n_toys": n_alt,
                                            "seed": base_seed + 4000,
                                            "bh_mc_variance": var_even * (bh_scale ** 2),
                                            "fit_mc_bh_template": bh_even * bh_scale,
                                        },
                                    },
                                ]
                            )

                    if diff_workers > 1 and len(toy_tasks) > 1:
                        ctx = multiprocessing.get_context("fork" if sys.platform.startswith("linux") else "spawn")
                        with concurrent.futures.ProcessPoolExecutor(
                            max_workers=min(int(diff_workers), len(toy_tasks)), mp_context=ctx
                        ) as ex:
                            toy_map = dict(ex.map(_run_mass_toy_job, toy_tasks))
                    else:
                        toy_map = dict(_run_mass_toy_job(t) for t in toy_tasks)

                    toys_out = toy_map["primary"]
                    if bh_scale == 1.0:
                        alt_toys_out = {k: v for k, v in toy_map.items() if k != "primary"}

                scale_entry: dict[str, Any] = {
                    "bh_scale": bh_scale,
                    "bh_expected_50MeV": bh_scaled.tolist(),
                    "bh_mc_error_50MeV": (bh_mc_err_50 * bh_scale).tolist(),
                    "bh_expected_total": float(bh_scaled.sum()),
                    "models": models_out,
                    "exp_quadratic_toys": toys_out,
                }
                if alt_toys_out is not None:
                    scale_entry["alternate_model_and_disjoint_template_toys"] = alt_toys_out
                by_scale[scale_tag] = scale_entry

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

        # Assemble only verified compatible cached runs matching current inputs, code, and config
        paper_diff_ref = json.loads(PAPER_DIFF_AUDIT.read_text())
        diff_compact_runs: dict[str, Any] = {}
        flat_csv_rows: list[dict[str, Any]] = []
        for sp in diff_runs_spec:
            rk, sp_energy, sp_cfg, sp_lumi, sp_wsig, sp_bhsc, sp_ntoys, sp_obs = sp
            cfile = cache_dir / f"{rk}.json"
            if rk in results_by_key:
                rec = results_by_key[rk]
            elif cfile.is_file():
                expected_fp = _diff_cache_fingerprint(
                    rk,
                    sp_energy,
                    sp_cfg,
                    sp_lumi,
                    sp_wsig,
                    sp_bhsc,
                    sp_ntoys,
                    sp_obs,
                    signal_norm_roots[sp_energy],
                    bh_npz_paths[sp_energy],
                    benchmark["samples"][sp_energy],
                )
                if expected_fp is None:
                    continue
                try:
                    cand_rec = json.loads(cfile.read_text())
                except (OSError, ValueError):
                    continue
                if cand_rec.get("cache_fingerprint") != expected_fp:
                    continue
                rec = cand_rec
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
