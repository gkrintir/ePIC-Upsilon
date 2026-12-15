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
from mass_fit_bh import (
    BACKGROUND_MODELS,
    STATES,
    fit_and_profile_mass_bh,
    propagate_shape_uncertainty_to_intervals,
    run_mass_fit_toys,
)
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
from upsilon_esr.reconstruction import (
    MASSES as UPSILON_MASSES,
    SHAPE_NAMES,
    fit_combined_mass,
    mass_probabilities,
)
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
        s2c_50 = (
            np.asarray(tpl["sumw2_cross_bins"], dtype=float).reshape(-1, 2).sum(axis=1)
            if "sumw2_cross_bins" in tpl
            else None
        )
        G = float(tpl["generated_sumw"])
        Vg = float(tpl["generated_sumw2"])
        cov_h = ratio_covariance(s50, s2_50, G, Vg, cross_sumw2=s2c_50)
        np.fill_diagonal(cov_h, v50)
        scale = 0.5 * float(lumi) * 1000.0 * float(rates_e[h]["cross_section_pb"])
        exp50 += scale * eff50
        var50 += (scale ** 2) * v50
        cov50 += (scale ** 2) * cov_h
    return exp50, np.sqrt(np.maximum(0.0, var50)), cov50


def _partition_50mev_bh_moments(
    tpl_by_h: dict[str, dict[str, Any]],
    cands_by_h: dict[str, dict[str, Any]],
    rates_e: dict[str, Any],
    lumi: float,
    setting: str,
    sel_mode: str,
    chunk_group_by_h: dict[str, set[int]],
) -> dict[str, tuple[np.ndarray, np.ndarray]] | None:
    """Evaluate independent half-template 50-MeV expectations and variances for a chunk partition."""
    edges_50 = MASS_EDGES[::2]
    halves = {
        "A": [np.zeros(80, dtype=float), np.zeros(80, dtype=float)],
        "B": [np.zeros(80, dtype=float), np.zeros(80, dtype=float)],
    }
    for h in ("hminus", "hplus"):
        tpl = tpl_by_h[h]
        by_id = inspect_template(tpl)
        cands = cands_by_h[h]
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
        fw2_cross = np.asarray(cands.get("foam_weight_cross_sq", fw2), dtype=float)
        has_frac = "foam_weight_cross_sq" in cands
        m_arr = np.asarray(cands["reco_mass"], dtype=float)
        scale = 0.5 * float(lumi) * 1000.0 * float(rates_e[h]["cross_section_pb"])
        in_A_set = chunk_group_by_h[h]
        in_A_cand = np.isin(cidx, np.fromiter(in_A_set, dtype=np.int64))
        for label, mask_cand, pred in (
            ("A", in_A_cand, lambda idx: idx in in_A_set),
            ("B", ~in_A_cand, lambda idx: idx not in in_A_set),
        ):
            G_p = sum(float(c["generated_sumw"]) for idx, c in by_id.items() if pred(idx))
            Vg_p = sum(float(c["generated_sumw2"]) for idx, c in by_id.items() if pred(idx))
            if G_p <= 0:
                return None
            m_p = sel & mask_cand
            s50, _ = np.histogram(m_arr[m_p], bins=edges_50, weights=fw[m_p])
            v50, _ = np.histogram(m_arr[m_p], bins=edges_50, weights=fw2[m_p])
            f_p = s50 / G_p
            if has_frac:
                vc50, _ = np.histogram(m_arr[m_p], bins=edges_50, weights=fw2_cross[m_p])
                var_f = np.maximum(0.0, (v50 - 2.0 * f_p * vc50 + (f_p ** 2) * Vg_p) / (G_p ** 2))
            else:
                var_f = ((1.0 - f_p) ** 2 * v50 + (f_p ** 2) * np.maximum(0.0, Vg_p - v50)) / (G_p ** 2)
            halves[label][0] += scale * f_p
            halves[label][1] += (scale ** 2) * var_f
    return {
        "A": (halves["A"][0], halves["A"][1]),
        "B": (halves["B"][0], halves["B"][1]),
    }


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
    tpl_by_h = {json.loads(p.read_text())["helicity"]: json.loads(p.read_text()) for p in template_paths}
    cands_by_h = {h: load_bh_candidates(bh_npz_paths_e[h]) for h in ("hminus", "hplus")}
    even_sets = {
        h: {idx for idx in inspect_template(tpl_by_h[h]) if idx % 2 == 0}
        for h in ("hminus", "hplus")
    }
    part = _partition_50mev_bh_moments(
        tpl_by_h, cands_by_h, rates_e, lumi, setting, sel_mode, even_sets
    )
    if part is None:
        return None
    return {"even": part["A"], "odd": part["B"]}


def _independent_random_half_splits_50mev(
    template_paths: list[Path],
    bh_npz_paths_e: dict[str, Path],
    rates_e: dict[str, Any],
    lumi: float,
    setting: str,
    sel_mode: str,
    *,
    n_splits: int = 10,
    seed: int = 20261214,
) -> list[dict[str, tuple[np.ndarray, np.ndarray]]] | None:
    """Draw ``n_splits`` independent balanced 500/500 chunk partitions per helicity."""
    if not all(Path(p).is_file() for p in [*template_paths, *bh_npz_paths_e.values()]):
        return None
    tpl_by_h = {json.loads(p.read_text())["helicity"]: json.loads(p.read_text()) for p in template_paths}
    cands_by_h = {h: load_bh_candidates(bh_npz_paths_e[h]) for h in ("hminus", "hplus")}
    ids_by_h = {h: sorted(inspect_template(tpl_by_h[h]).keys()) for h in ("hminus", "hplus")}
    if any(len(ids_by_h[h]) < 4 for h in ("hminus", "hplus")):
        return None
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(n_splits):
        grp = {}
        for h in ("hminus", "hplus"):
            ids = np.asarray(ids_by_h[h], dtype=int)
            perm = rng.permutation(ids)
            grp[h] = set(int(x) for x in perm[: len(ids) // 2])
        part = _partition_50mev_bh_moments(
            tpl_by_h, cands_by_h, rates_e, lumi, setting, sel_mode, grp
        )
        if part is not None:
            out.append(part)
    return out


def _pauli_detector_reweighted_50mev_bh(
    bh_50_nom: np.ndarray,
    edges_50: np.ndarray,
    bh_npz_paths_e: dict[str, Path],
    rates_e: dict[str, Any],
    lumi: float,
    energy: str,
    setting: str,
    sel_mode: str,
) -> tuple[np.ndarray, dict[str, Any]] | None:
    """Reweight 50-MeV BH mass spectrum using the 2D detector-selected Pauli (W_reco, m_reco) scan."""
    if not QED_VALIDATION_PATH.is_file():
        return None
    qed_ref = json.loads(QED_VALIDATION_PATH.read_text())
    det_scan = (
        qed_ref.get("identical_electron_pauli_checks_fiducial", {})
        .get("detector_selected_pauli_vs_w_and_mass", {})
    )
    rkey = "9x275_q2_lt_10_5bin" if energy == "9x275" else "9x130_q2_lt_10_3bin"
    reg = det_scan.get(rkey)
    if not reg:
        return None
    skey = "proton_tagged" if sel_mode == "proton-tagged" else "inclusive"
    sub = reg.get(skey)
    if not sub:
        return None

    we = np.asarray(reg["w_edges_GeV"], dtype=float)
    me = np.asarray(reg["mass_edges_0p5GeV"], dtype=float)
    r2d = np.asarray(sub["ratio_2d_w_by_mass_0p5GeV"], dtype=float)

    if all(Path(p).is_file() for p in bh_npz_paths_e.values()):
        reweighted = np.zeros(len(edges_50) - 1, dtype=float)
        for h in ("hminus", "hplus"):
            c = load_bh_candidates(bh_npz_paths_e[h])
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
            scale = 0.5 * float(lumi) * 1000.0 * float(rates_e[h]["cross_section_pb"])
            m_sel = np.asarray(c["reco_mass"][sel], dtype=float)
            w_sel = np.asarray(c["reco_W"][sel], dtype=float)
            fw_sel = np.asarray(c["foam_weight"][sel], dtype=float)
            wi = np.clip(np.searchsorted(we, w_sel, side="right") - 1, 0, len(we) - 2)
            mi = np.clip(np.searchsorted(me, m_sel, side="right") - 1, 0, len(me) - 2)
            h50, _ = np.histogram(m_sel, bins=edges_50, weights=fw_sel * r2d[wi, mi])
            reweighted += (scale / G) * h50
    else:
        centers = 0.5 * (edges_50[:-1] + edges_50[1:])
        m_ratios = np.array([float(b["pauli_over_epic_ratio"]) for b in sub["by_mass_reco_0p5GeV_bin"]])
        m_centers = 0.5 * (me[:-1] + me[1:])
        fac = np.interp(centers, m_centers, m_ratios)
        reweighted = bh_50_nom * fac

    nom_tot = float(bh_50_nom.sum())
    rew_tot = float(reweighted.sum())
    return reweighted, {
        "regime_key": rkey,
        "selection_key": skey,
        "nominal_bh_total_8_12_GeV": nom_tot,
        "pauli_reweighted_bh_total_8_12_GeV": rew_tot,
        "effective_pauli_over_epic_ratio": (rew_tot / nom_tot) if nom_tot > 0 else 1.0,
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
    """Compute weighted reco_Q2 composition and evaluate detector-selected Pauli (W_reco, m_reco) exchange."""
    if not QED_VALIDATION_PATH.is_file():
        return None
    qed_ref = json.loads(QED_VALIDATION_PATH.read_text())
    pauli_sec = qed_ref["identical_electron_pauli_checks_fiducial"]
    excl_slices = pauli_sec["exclusive_q2_slices"]
    det_scan = pauli_sec.get("detector_selected_pauli_vs_w_and_mass", {})
    out: dict[str, Any] = {}
    for energy, setting, lumi_tag in (("9x275", "9x275-hiacc", 2.5), ("9x130", "9x130", 10.0)):
        npzs = {h: bh_candidates_dir / f"{setting}_{h}.npz" for h in ("hminus", "hplus")}
        if not all(p.is_file() for p in npzs.values()):
            return None
        cands = {h: load_bh_candidates(p) for h, p in npzs.items()}
        rkey = "9x275_q2_lt_10_5bin" if energy == "9x275" else "9x130_q2_lt_10_3bin"
        reg = det_scan.get(rkey)
        out[energy] = {}
        for sel_mode, sel_short, lumi in (
            ("proton-tagged", "tagged", lumi_tag),
            ("inclusive", "inclusive", 10.0),
        ):
            w_slices = np.zeros(4, dtype=float)
            tagger_scen1_hi = 0.0
            central_scen2_hi = 0.0
            tot_hi = 0.0
            pauli_det_tot = 0.0
            skey_det = "proton_tagged" if sel_mode == "proton-tagged" else "inclusive"
            sub_det = reg.get(skey_det) if reg else None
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
                s_eta = np.asarray(c["reco_scat_eMinus_eta"][sel], dtype=float)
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
                tagger_scen1_hi += float(ev_w[hi_mask & np.isfinite(s_eta) & (s_eta < -5.0)].sum())
                central_scen2_hi += float(ev_w[hi_mask & np.isfinite(s_eta) & (np.abs(s_eta) <= 4.0)].sum())
                if sub_det is not None and len(ev_w):
                    we = np.asarray(reg["w_edges_GeV"], dtype=float)
                    me = np.asarray(reg["mass_edges_0p5GeV"], dtype=float)
                    r2d = np.asarray(sub_det["ratio_2d_w_by_mass_0p5GeV"], dtype=float)
                    w_sel = np.asarray(c["reco_W"][sel], dtype=float)
                    m_sel = np.asarray(c["reco_mass"][sel], dtype=float)
                    wi = np.clip(np.searchsorted(we, w_sel, side="right") - 1, 0, len(we) - 2)
                    mi = np.clip(np.searchsorted(me, m_sel, side="right") - 1, 0, len(me) - 2)
                    pauli_det_tot += float(np.sum(ev_w * r2d[wi, mi]))

            w_tot = max(float(w_slices.sum()), 1e-30)
            frac_dict = {
                "q2_lt_0p05": float(w_slices[0] / w_tot),
                "q2_0p05_to_1p0": float(w_slices[1] / w_tot),
                "q2_1p0_to_10p0": float(w_slices[2] / w_tot),
                "q2_gt_10p0": float(w_slices[3] / w_tot),
            }
            folded_upper = fold_pauli_q2_composition(frac_dict, excl_slices, energy)
            core_weights = {
                "q2_lt_0p05": frac_dict["q2_lt_0p05"],
                "q2_0p05_to_1p0": frac_dict["q2_0p05_to_1p0"],
                "q2_1p0_to_10p0": 0.0,
                "q2_gt_10p0": 0.0,
            }
            folded_core_q2_lt_1 = fold_pauli_q2_composition(core_weights, excl_slices, energy)
            det_eval = None
            if sub_det is not None:
                det_eval = {
                    "regime_key": rkey,
                    "benchmark_overall_ratio": sub_det["overall_8_to_12_GeV"]["pauli_over_epic_ratio"],
                    "benchmark_overall_ratio_mc_se": sub_det["overall_8_to_12_GeV"]["ratio_mc_se"],
                    "benchmark_quantum_interference_only_ratio": sub_det["overall_8_to_12_GeV"][
                        "quantum_interference_only_ratio"
                    ],
                    "reconstructed_sample_2d_reweighted_events": float(pauli_det_tot),
                    "reconstructed_sample_effective_pauli_ratio": float(pauli_det_tot / w_tot),
                    "by_w_reco_bin": sub_det["by_w_reco_bin"],
                }
            out[energy][sel_short] = {
                "luminosity_invfb": lumi,
                "total_expected_8_12_GeV": float(w_tot),
                "weighted_reco_q2_fractions": frac_dict,
                "fraction_reco_q2_lt_1_GeV2": float(frac_dict["q2_lt_0p05"] + frac_dict["q2_0p05_to_1p0"]),
                "high_q2_scattered_electron_topology": {
                    "note": (
                        "Every accepted candidate requires a scattered-electron assignment by construction "
                        "(Scenario 1 low-Q2 tagger vs Scenario 2 third central electron); suppression of "
                        "identical-electron exchange is therefore evaluated explicitly through MinUpsilonDiff "
                        "pair assignment and detector acceptance as a function of (W_reco, m_reco)."
                    ),
                    "scenario1_tagger_fraction_when_reco_q2_ge_1": (
                        float(tagger_scen1_hi / tot_hi) if tot_hi > 0 else 0.0
                    ),
                    "scenario2_central_fraction_when_reco_q2_ge_1": (
                        float(central_scen2_hi / tot_hi) if tot_hi > 0 else 0.0
                    ),
                },
                "pauli_truth_folded_q2_lt_1_diagnostic": folded_core_q2_lt_1,
                "pauli_truth_folded_unordered_all_q2_diagnostic": folded_upper,
                "detector_selected_pauli_w_and_mass_evaluation": det_eval,
                "modeling_note": (
                    "Evaluated through actual central/tagger electron acceptance and MinUpsilonDiff pair assignment, "
                    "identical-electron exchange vanishes for Q^2_true <= 1 GeV^2 (ratio 1.000 +- 0.001 across all W "
                    "because pT > 1.8 GeV requires Q^2_true > 3.24 GeV^2 to mis-pair the scattered electron), and for "
                    "0 < Q^2_true <= 10 GeV^2 shifts the integrated rate by +2.4% to +4.7% concentrated in the highest "
                    "W_reco bin (+15.5% tagged / +11.2% inclusive in 65-100 GeV at 9x275; +22.3% in 50-70 GeV at 9x130). "
                    "The 2D (W_reco, m_reco) distortion is propagated directly into the mass-fit shape uncertainty and "
                    "W_gp / differential closure stress tests."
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


def _max_abs_pull_from_closure(cc: dict[str, Any] | None) -> float | None:
    if not cc:
        return None
    if cc.get("max_abs_pull") is not None:
        return float(cc["max_abs_pull"])
    pulls = [
        abs(float(x))
        for x in (cc.get("bias_over_nominal_sampling_sd") or [])
        if x is not None and np.isfinite(x)
    ]
    return max(pulls) if pulls else None


def _compact_differential_case(entry: dict[str, Any]) -> dict[str, Any]:
    """Extract compact, deterministic, publication-complete records from a differential case."""
    if "inference" not in entry:
        return dict(entry)
    obs = entry["observable"]
    edges = entry["selected_edges"]
    bkg = entry["background_summary"]
    inf = entry["inference"]
    phys = json.loads(json.dumps(entry["physics_summary"]))
    scaling = entry["cross_section_scaling"]
    factors = np.asarray(scaling.get("factors", []), dtype=float)
    coarse = inf.get("coarse", {})
    truth_exp = (
        coarse.get("reference_truth")
        if coarse.get("reference_truth") is not None
        else coarse.get("truth_expected")
    )

    bh_norm_stress = []
    for item in entry.get("bh_normalization_stress", []):
        rec = dict(item)
        cc_b = rec.get("coarse_closure") or {}
        rec["max_abs_pull"] = _max_abs_pull_from_closure(cc_b)
        rec["bias_over_nominal_sampling_sd"] = cc_b.get("bias_over_nominal_sampling_sd")
        bh_norm_stress.append(rec)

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
        "bh_normalization_stress": bh_norm_stress,
    }
    if "pauli_detector_exchange_stress" in entry:
        out["pauli_detector_exchange_stress"] = entry["pauli_detector_exchange_stress"]

    if obs in ("pt2", "abs_t_via_pt2"):
        sl = inf.get("slope", {})
        slope_toys = inf.get("slope_toys") or []
        ref_b = sl.get("b")
        ref_toy: dict[str, Any] = {}
        if slope_toys:
            if ref_b is not None:
                ref_toy = min(
                    slope_toys,
                    key=lambda t: abs(float(t.get("input_b", 0.0)) - float(ref_b)),
                )
            else:
                ref_toy = slope_toys[0]
        cov_summary: dict[str, Any] = {}
        if slope_toys:
            covs = [float(t["coverage"]) for t in slope_toys if t.get("coverage") is not None]
            cov_summary = {
                "n_injected_slopes": len(slope_toys),
                "min_coverage": min(covs) if covs else None,
                "max_coverage": max(covs) if covs else None,
                "reference_input_b": ref_toy.get("input_b"),
                "reference_coverage": ref_toy.get("coverage"),
                "reference_coverage_mc_se": ref_toy.get("coverage_mc_se"),
                "all_pass": all(t.get("status") == "PASS_CONDITIONAL" for t in slope_toys),
                "per_injected_slope": [
                    {
                        "input_b": t.get("input_b"),
                        "n_toys": t.get("n_toys"),
                        "successful_toys": t.get("successful_toys"),
                        "coverage": t.get("coverage"),
                        "coverage_mc_se": t.get("coverage_mc_se"),
                        "mean_b": t.get("mean_b"),
                        "sampling_sd": t.get("sampling_sd"),
                        "bias": t.get("bias"),
                        "bias_over_sd": t.get("bias_over_sd"),
                        "boundary_fraction": t.get("boundary_fraction"),
                        "failed_fraction": t.get("failed_fraction"),
                        "status": t.get("status"),
                    }
                    for t in slope_toys
                ],
            }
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
            "toy_bias": sl.get("toy_bias") if sl.get("toy_bias") is not None else ref_toy.get("bias"),
            "toy_sd": sl.get("toy_sd") if sl.get("toy_sd") is not None else ref_toy.get("sampling_sd"),
            "standardized_bias": (
                sl.get("standardized_bias")
                if sl.get("standardized_bias") is not None
                else ref_toy.get("bias_over_sd")
            ),
            "boundary_fraction": (
                sl.get("boundary_fraction")
                if sl.get("boundary_fraction") is not None
                else ref_toy.get("boundary_fraction")
            ),
            "failure_fraction": (
                sl.get("failure_fraction")
                if sl.get("failure_fraction") is not None
                else ref_toy.get("failed_fraction")
            ),
            "coverage_summary": cov_summary if cov_summary else (inf.get("coverage_summary") or {}),
            "response_mc": inf.get("response_mc"),
            "model_adequacy": inf.get("model_adequacy"),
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
                "max_abs_pull": _max_abs_pull_from_closure(st.get("coarse_closure")),
                "bias_over_nominal_sampling_sd": (st.get("coarse_closure") or {}).get(
                    "bias_over_nominal_sampling_sd"
                ),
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
                "max_abs_pull": _max_abs_pull_from_closure(st.get("coarse_closure")),
                "bias_over_nominal_sampling_sd": (st.get("coarse_closure") or {}).get(
                    "bias_over_nominal_sampling_sd"
                ),
            }
            for st in entry.get("stress_tests", [])
        ]
    return out


def _diff_imported_code_sha256() -> dict[str, str]:
    """Hash run_full_yee_with_bh.py, differential_bh.py, and all imported analysis/reoptimization modules."""
    code_paths = [
        Path(__file__).resolve(),
        DIFF_CODE_PATH,
        REPO / "analysis/scripts/background/project_bh.py",
        REPO / "analysis/scripts/proton_selection.py",
        REPO / "plotting/upsilon_esr/differential.py",
        *sorted((REPO / "analysis/scripts/reoptimization").glob("*.py")),
    ]
    hashes: dict[str, str] = {}
    for p in code_paths:
        if p.is_file():
            try:
                key = str(p.resolve().relative_to(REPO.resolve()))
            except ValueError:
                key = p.name
            hashes[key] = _sha256(p)
    if QED_VALIDATION_PATH.is_file():
        hashes["analysis/data/bh_pilot/qed_literature_validation.json"] = _sha256(QED_VALIDATION_PATH)
    return hashes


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
    """Compute strict SHA-256 fingerprint over inputs, config, imported code, seed, observables, and toy count."""
    for p in [*sig_roots_e.values(), *bh_npz_paths_e.values()]:
        if not Path(p).is_file():
            return None
    manifest = {
        "schema_version": 3,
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
        "code_sha256": _diff_imported_code_sha256(),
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
            n_ms_splits = 10 if energy == "9x275" else 5
            n_ms_toys = 50
            random_splits = (
                _independent_random_half_splits_50mev(
                    tpl_paths,
                    bh_npz_paths[energy],
                    benchmark["samples"][energy],
                    lumi,
                    setting,
                    selection,
                    n_splits=n_ms_splits,
                    seed=20261214 + int(round(10 * lumi)) + (100 if sel_short == "inclusive" else 0),
                )
                if (mass_toys >= 400 and results_dir.name == "bh_yee_fiducial")
                else None
            )
            pauli_mass_rew = _pauli_detector_reweighted_50mev_bh(
                bh_50_nom,
                edges_50,
                bh_npz_paths[energy],
                benchmark["samples"][energy],
                lumi,
                energy,
                setting,
                selection,
            )

            dscb_frac_810_1200 = {}
            for s in STATES:
                sh_arr = np.array(
                    [calibrations[s]["parameters"][n]["value"] for n in SHAPE_NAMES], dtype=float
                )
                p_full = mass_probabilities(edges_50, sh_arr)
                dscb_frac_810_1200[s] = float(np.sum(p_full[2:]))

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

                # Edge-excised [8.10, 12.00] GeV fit removing EpIC M_truth >= 8.00 GeV cutoff depletion bins
                fit_810 = fit_and_profile_mass_bh(
                    edges_50[2:],
                    {s: sig_means[s][2:] for s in STATES},
                    calibrations,
                    bh_scaled[2:],
                    luminosity_invfb=lumi,
                    background_model="exp_quadratic",
                    float_common_shape=True,
                    profile_intervals=False,
                    bh_mc_variance=bh_var_scaled[2:],
                    bh_mc_covariance=bh_cov_scaled[2:, 2:],
                )
                mapped_810_yields = {
                    s: float(
                        fit_810["fit_summary"]["states"][s]["fitted_yield"]
                        / max(dscb_frac_810_1200[s], 1e-12)
                    )
                    for s in STATES
                }

                # Detector-selected Pauli (W_reco, m_reco) mass-shape reweighted fit
                pauli_fit_yields = None
                pauli_meta = None
                if pauli_mass_rew is not None:
                    bh_pauli_50, pauli_meta = pauli_mass_rew
                    fit_pauli = fit_and_profile_mass_bh(
                        edges_50,
                        sig_means,
                        calibrations,
                        bh_pauli_50 * bh_scale,
                        luminosity_invfb=lumi,
                        background_model="exp_quadratic",
                        float_common_shape=True,
                        profile_intervals=False,
                        bh_mc_variance=bh_var_scaled,
                    )
                    pauli_fit_yields = {
                        s: float(fit_pauli["fit_summary"]["states"][s]["fitted_yield"])
                        for s in STATES
                    }

                nom_yields = {
                    s: float(models_out["exp_quadratic"]["fit_summary"]["states"][s]["fitted_yield"])
                    for s in STATES
                }
                shape_shifts_by_state: dict[str, dict[str, float]] = {}
                shape_sigma_by_state: dict[str, float] = {}
                for s in STATES:
                    shifts_s = {
                        "edge_excised_8p10_12p00_exp_quadratic": mapped_810_yields[s] - nom_yields[s],
                        "exp_cubic": float(
                            models_out["exp_cubic"]["fit_summary"]["states"][s]["fitted_yield"]
                        )
                        - nom_yields[s],
                        "mc_template": float(
                            models_out["mc_template"]["fit_summary"]["states"][s]["fitted_yield"]
                        )
                        - nom_yields[s],
                    }
                    if pauli_fit_yields is not None:
                        shifts_s["pauli_detector_mass_shape"] = pauli_fit_yields[s] - nom_yields[s]
                    shape_shifts_by_state[s] = shifts_s
                    shape_sigma_by_state[s] = float(max(abs(v) for v in shifts_s.values()))

                intervals_with_shape = propagate_shape_uncertainty_to_intervals(
                    models_out["exp_quadratic"]["intervals"],
                    shape_sigma_by_state,
                    shape_shifts_by_state,
                )

                b0 = float(bh_scaled[0])
                b1 = float(bh_scaled[1])
                e0 = float(np.sqrt(max(bh_var_scaled[0], 1e-30)))
                e1 = float(np.sqrt(max(bh_var_scaled[1], 1e-30)))
                shape_audit = {
                    "lower_boundary_generator_cutoff_diagnostic": {
                        "bin_8p00_8p05_bh_events": b0,
                        "bin_8p00_8p05_mc_error": e0,
                        "bin_8p05_8p10_bh_events": b1,
                        "bin_8p05_8p10_mc_error": e1,
                        "bin0_to_bin1_ratio": (b0 / b1) if b1 > 0 else None,
                        "deviance_full_8p00_12p00": float(
                            models_out["exp_quadratic"]["fit_summary"]["poisson_deviance"]
                        ),
                        "deviance_excised_8p10_12p00": float(
                            fit_810["fit_summary"]["poisson_deviance"]
                        ),
                        "mapped_yields_from_8p10_12p00_fit": mapped_810_yields,
                        "true_signal_yields_8p00_12p00": {
                            s: float(sig_means[s].sum()) for s in STATES
                        },
                        "root_cause_note": (
                            "EpIC v1.1.8 generates BH only for M_truth >= 8.00 GeV (Q'^2 >= 64 GeV^2); "
                            "detector bremsstrahlung/resolution migrates events out of [8.00, 8.05) GeV "
                            "below 8.00 GeV without upward feed-in from M_truth < 8.00 GeV, pulling "
                            "quadratic curvature b2 negative on [8.00, 12.00] GeV. Excising [8.00, 8.10) GeV "
                            "recovers the injected 1S yield within < 1%."
                        ),
                    },
                    "pauli_detector_mass_shape_check": (
                        {
                            **pauli_meta,
                            "fitted_yields_exp_quadratic_on_pauli_reweighted_bh": pauli_fit_yields,
                        }
                        if (pauli_meta is not None and pauli_fit_yields is not None)
                        else None
                    ),
                    "background_shape_sigma_envelope_by_state": shape_sigma_by_state,
                    "shape_shifts_vs_primary_by_state": shape_shifts_by_state,
                }

                run_toys_here = (bh_scale == 1.0) or (
                    scen_key in ("9x275_tagged_L2p5", "9x130_tagged_L1")
                )
                toys_out = None
                alt_toys_out = None
                multisplit_audit = None
                if run_toys_here and mass_toys > 0:
                    bh_smooth_truth = np.asarray(
                        models_out["exp_quadratic"]["fitted_components"]["background"],
                        dtype=float,
                    )
                    base_seed = 20261211 + int(round(10 * lumi)) + (0 if bh_scale == 1.0 else 500)
                    extra_sig = shape_sigma_by_state if bh_scale == 1.0 else None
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
                                "extra_yield_sigma": extra_sig,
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
                                        "extra_yield_sigma": extra_sig,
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
                                        "extra_yield_sigma": extra_sig,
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
                                            "extra_yield_sigma": extra_sig,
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
                                            "extra_yield_sigma": extra_sig,
                                        },
                                    },
                                ]
                            )
                        if random_splits is not None:
                            for sp_i, sp_pair in enumerate(random_splits):
                                bh_a, var_a = sp_pair["A"]
                                bh_b, var_b = sp_pair["B"]
                                toy_tasks.extend(
                                    [
                                        {
                                            "key": f"__ms_{sp_i}_A_gen_B_cal",
                                            "kwargs": {
                                                "edges": edges_50,
                                                "signal_means": sig_means,
                                                "calibrations": calibrations,
                                                "bh_expected": bh_a,
                                                "background_model": "exp_quadratic",
                                                "float_common_shape": True,
                                                "n_toys": n_ms_toys,
                                                "seed": base_seed + 10000 + 20 * sp_i,
                                                "bh_mc_variance": var_b,
                                                "fit_mc_bh_template": bh_b,
                                                "extra_yield_sigma": extra_sig,
                                            },
                                        },
                                        {
                                            "key": f"__ms_{sp_i}_B_gen_A_cal",
                                            "kwargs": {
                                                "edges": edges_50,
                                                "signal_means": sig_means,
                                                "calibrations": calibrations,
                                                "bh_expected": bh_b,
                                                "background_model": "exp_quadratic",
                                                "float_common_shape": True,
                                                "n_toys": n_ms_toys,
                                                "seed": base_seed + 10001 + 20 * sp_i,
                                                "bh_mc_variance": var_a,
                                                "fit_mc_bh_template": bh_a,
                                                "extra_yield_sigma": extra_sig,
                                            },
                                        },
                                    ]
                                )

                    n_pool = max(int(diff_workers), min(os.cpu_count() or 2, 8))
                    if n_pool > 1 and len(toy_tasks) > 1:
                        ctx = multiprocessing.get_context("fork" if sys.platform.startswith("linux") else "spawn")
                        with concurrent.futures.ProcessPoolExecutor(
                            max_workers=min(n_pool, len(toy_tasks)), mp_context=ctx
                        ) as ex:
                            toy_map = dict(ex.map(_run_mass_toy_job, toy_tasks))
                    else:
                        toy_map = dict(_run_mass_toy_job(t) for t in toy_tasks)

                    toys_out = toy_map["primary"]
                    if bh_scale == 1.0:
                        alt_toys_out = {
                            k: v for k, v in toy_map.items() if k != "primary" and not k.startswith("__ms_")
                        }
                        ms_items = sorted(
                            ((k, v) for k, v in toy_map.items() if k.startswith("__ms_")),
                            key=lambda kv: kv[0],
                        )
                        if ms_items:
                            ms_states: dict[str, Any] = {}
                            for s in STATES:
                                stat_covs = [
                                    float(v["states"][s]["profile_coverage"]) for _, v in ms_items
                                ]
                                prop_covs = [
                                    float(v["states"][s]["shape_propagated_coverage"])
                                    for _, v in ms_items
                                ]
                                biases = [
                                    float(v["states"][s]["bias"])
                                    for _, v in ms_items
                                    if v["states"][s]["bias"] is not None
                                ]
                                means = [
                                    float(v["states"][s]["toy_mean"])
                                    for _, v in ms_items
                                    if v["states"][s]["toy_mean"] is not None
                                ]
                                ms_states[s] = {
                                    "true_yield": float(sig_means[s].sum()),
                                    "mean_bias_across_directions": (
                                        float(np.mean(biases)) if biases else None
                                    ),
                                    "sd_of_direction_means": (
                                        float(np.std(means, ddof=1)) if len(means) > 1 else 0.0
                                    ),
                                    "unconditional_mean_stat_coverage": float(np.mean(stat_covs)),
                                    "median_direction_stat_coverage": float(np.median(stat_covs)),
                                    "min_direction_stat_coverage": float(np.min(stat_covs)),
                                    "max_direction_stat_coverage": float(np.max(stat_covs)),
                                    "per_direction_stat_coverages": [round(x, 4) for x in stat_covs],
                                    "unconditional_mean_shape_propagated_coverage": float(
                                        np.mean(prop_covs)
                                    ),
                                    "median_direction_shape_propagated_coverage": float(
                                        np.median(prop_covs)
                                    ),
                                    "min_direction_shape_propagated_coverage": float(
                                        np.min(prop_covs)
                                    ),
                                    "max_direction_shape_propagated_coverage": float(
                                        np.max(prop_covs)
                                    ),
                                    "per_direction_shape_propagated_coverages": [
                                        round(x, 4) for x in prop_covs
                                    ],
                                }
                            multisplit_audit = {
                                "n_independent_random_splits": len(ms_items) // 2,
                                "n_directions": len(ms_items),
                                "toys_per_direction": n_ms_toys,
                                "total_toys": n_ms_toys * len(ms_items),
                                "states": ms_states,
                            }

                scale_entry: dict[str, Any] = {
                    "bh_scale": bh_scale,
                    "bh_expected_50MeV": bh_scaled.tolist(),
                    "bh_mc_error_50MeV": (bh_mc_err_50 * bh_scale).tolist(),
                    "bh_expected_total": float(bh_scaled.sum()),
                    "models": models_out,
                    "intervals_with_background_shape_uncertainty": intervals_with_shape,
                    "background_shape_and_cutoff_systematics": shape_audit,
                    "exp_quadratic_toys": toys_out,
                }
                if alt_toys_out is not None:
                    scale_entry["alternate_model_and_disjoint_template_toys"] = alt_toys_out
                if multisplit_audit is not None:
                    scale_entry["independent_multisplit_coverage_audit"] = multisplit_audit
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
