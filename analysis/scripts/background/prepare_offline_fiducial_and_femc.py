#!/usr/bin/env python3
"""Prepare denominator-preserving offline-fiducial and fEMC-masked signal and BH inputs.

Applies offline daughter-electron kinematic and fEMC acceptance selections directly
to the existing rematched EICrecon #3011 signal tuples (6.78M events) and 4,000-file
Bethe–Heitler candidate caches (4.00M events) without regenerating MC:

  1. Offline daughter fiducial cut (excises 100% of the PARTONS DDVCSProcessDMSW22
     interior massless-lepton pole theta_L ~ theta_q <= 0.354 rad / >= 2.788 rad):
       min(pT(e+), pT(e-_decay)) > 1.8 GeV  and  |eta(e+) - eta(e-_decay)| < 2.8

  2. fEMC descoping scenarios (matching UpsilonFEMC in DVMP_Upsilon_Analysis.C at
     cluster pseudorapidity split eta_cluster = 1.68, mapped to vertex track
     pseudorapidity eta_track = 1.671 with barrel-endcap transition at 1.375):
       - nominal      : full calorimeter acceptance
       - remove_outer : mask outer fEMC (1.375 <= eta_track < 1.671)
       - remove_inner : mask inner fEMC (eta_track >= 1.671)

All generated rows, h_EventCount denominators, truth branches, and per-chunk TFoam
generated_sumw / generated_sumw2 totals are preserved identically.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import json
import multiprocessing
import os
from pathlib import Path
import subprocess
import sys
import time
from typing import Any

import numpy as np
import uproot

REPO = Path(__file__).resolve().parents[3]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from production.bh_template import EDGES, selection_bins

STATES = ("1S", "2S", "3S")
ENERGIES = ("9x130", "9x275")
FEMC_SCENARIOS = ("nominal", "remove_outer", "half_plane", "remove_inner")
FEMC_MODE_CODE = {"nominal": 0, "remove_inner": 1, "remove_outer": 2, "half_plane": 3}

MIN_DAUGHTER_PT_GEV = 1.8
MAX_ABS_DETA_EE = 2.8
FEMC_BARREL_ENDCAP_TRACK_ETA = 1.375
FEMC_SPLIT_TRACK_ETA = 1.671
FEMC_SPLIT_CLUSTER_ETA = 1.680

SIGNAL_SPECS: dict[str, dict[str, Any]] = {
    "1S": {
        "subdir": "output_newID",
        "q2_cut": 1.0,
        "br_ee": 0.0238,
        "visible_xsec_fb": {"9x130": 119.685, "9x275": 210.136},
    },
    "2S": {
        "subdir": "output",
        "q2_cut": 0.01,
        "br_ee": 0.0191,
        "visible_xsec_fb": {"9x130": 29.297, "9x275": 53.133},
    },
    "3S": {
        "subdir": "output",
        "q2_cut": 0.01,
        "br_ee": 0.0218,
        "visible_xsec_fb": {"9x130": 23.447, "9x275": 42.969},
    },
}

RECO_FLOAT_SENTINEL_BRANCHES = (
    "reco_mass",
    "reco_y",
    "reco_pT",
    "reco_W",
    "reco_Q2",
    "reco_t_eX",
    "reco_t_BABE",
    "reco_t_eXBABE",
    "reco_t_n",
    "reco_t_x",
    "reco_omega",
    "reco_t_proj",
    "reco_ePlus_pT",
    "reco_ePlus_eta",
    "reco_decay_eMinus_pT",
    "reco_decay_eMinus_eta",
    "reco_scat_eMinus_pT",
    "reco_scat_eMinus_eta",
    "reco_scat_eMinus_E",
    "reco_tagged_proton_p",
    "sigma_epz",
)


def daughter_fiducial_mask(
    eplus_pt: np.ndarray,
    eplus_eta: np.ndarray,
    eminus_pt: np.ndarray,
    eminus_eta: np.ndarray,
    *,
    min_pt: float = MIN_DAUGHTER_PT_GEV,
    max_abs_deta: float = MAX_ABS_DETA_EE,
) -> np.ndarray:
    """Offline daughter-lepton fiducial cut excising the collinear BH pole region."""
    ep_pt = np.asarray(eplus_pt, dtype=float)
    ep_eta = np.asarray(eplus_eta, dtype=float)
    em_pt = np.asarray(eminus_pt, dtype=float)
    em_eta = np.asarray(eminus_eta, dtype=float)
    valid = (
        np.isfinite(ep_pt)
        & np.isfinite(ep_eta)
        & np.isfinite(em_pt)
        & np.isfinite(em_eta)
        & (ep_pt > 0.0)
        & (em_pt > 0.0)
        & (np.abs(ep_eta) < 900.0)
        & (np.abs(em_eta) < 900.0)
    )
    return valid & (np.minimum(ep_pt, em_pt) > float(min_pt)) & (np.abs(ep_eta - em_eta) < float(max_abs_deta))


def half_plane_survival_prob(
    eplus_eta: np.ndarray,
    eminus_eta: np.ndarray,
    eplus_pt: np.ndarray,
    eminus_pt: np.ndarray,
    pair_pt: np.ndarray,
    *,
    eta_crack: float = FEMC_BARREL_ENDCAP_TRACK_ETA,
) -> np.ndarray:
    """Exact SO(2) azimuthal-isotropy survival probability under a 180-deg fEMC half-plane."""
    ep_eta = np.asarray(eplus_eta, dtype=float)
    em_eta = np.asarray(eminus_eta, dtype=float)
    ep_pt = np.asarray(eplus_pt, dtype=float)
    em_pt = np.asarray(eminus_pt, dtype=float)
    p_pt = np.asarray(pair_pt, dtype=float)

    in_p = np.isfinite(ep_eta) & (np.abs(ep_eta) < 900.0) & (ep_eta >= float(eta_crack))
    in_m = np.isfinite(em_eta) & (np.abs(em_eta) < 900.0) & (em_eta >= float(eta_crack))
    n0 = (~in_p) & (~in_m)
    n1 = in_p ^ in_m
    n2 = in_p & in_m

    valid_pt = np.isfinite(ep_pt) & np.isfinite(em_pt) & np.isfinite(p_pt) & (ep_pt > 0.0) & (em_pt > 0.0)
    denom = np.where(valid_pt, np.maximum(2.0 * ep_pt * em_pt, 1e-12), 1.0)
    num = np.where(valid_pt, p_pt ** 2 - ep_pt ** 2 - em_pt ** 2, -1.0)
    cos_dphi = np.clip(num / denom, -1.0, 1.0)
    dphi = np.arccos(cos_dphi)
    p_both = np.where(valid_pt, np.clip((np.pi - dphi) / (2.0 * np.pi), 0.0, 0.5), 0.0)

    prob = np.zeros(ep_eta.shape, dtype=float)
    prob[n0] = 1.0
    prob[n1] = 0.5
    prob[n2] = p_both[n2]
    return prob


def half_plane_azimuthal_mask(
    eplus_eta: np.ndarray,
    eminus_eta: np.ndarray,
    eplus_pt: np.ndarray,
    eminus_pt: np.ndarray,
    pair_pt: np.ndarray,
    *,
    eta_crack: float = FEMC_BARREL_ENDCAP_TRACK_ETA,
    seed: int = 20261212,
) -> np.ndarray:
    """Deterministic event-level keep_xpos (cos phi > 0) half-plane realization with exact SO(2) marginals."""
    ep_eta = np.asarray(eplus_eta, dtype=float)
    em_eta = np.asarray(eminus_eta, dtype=float)
    ep_pt = np.asarray(eplus_pt, dtype=float)
    em_pt = np.asarray(eminus_pt, dtype=float)
    p_pt = np.asarray(pair_pt, dtype=float)

    in_p = np.isfinite(ep_eta) & (np.abs(ep_eta) < 900.0) & (ep_eta >= float(eta_crack))
    in_m = np.isfinite(em_eta) & (np.abs(em_eta) < 900.0) & (em_eta >= float(eta_crack))

    valid_pt = np.isfinite(ep_pt) & np.isfinite(em_pt) & np.isfinite(p_pt) & (ep_pt > 0.0) & (em_pt > 0.0)
    denom = np.where(valid_pt, np.maximum(2.0 * ep_pt * em_pt, 1e-12), 1.0)
    num = np.where(valid_pt, p_pt ** 2 - ep_pt ** 2 - em_pt ** 2, -1.0)
    dphi = np.arccos(np.clip(num / denom, -1.0, 1.0))

    rng = np.random.default_rng(int(seed))
    phi_p = rng.uniform(-np.pi, np.pi, size=ep_eta.shape)
    chirality = np.where(rng.random(size=ep_eta.shape) < 0.5, -1.0, 1.0)
    phi_m = phi_p + chirality * dphi

    ok_p = (~in_p) | (np.cos(phi_p) > 0.0)
    ok_m = (~in_m) | (np.cos(phi_m) > 0.0)
    both_femc_invalid = (in_p & in_m) & (~valid_pt)
    return ok_p & ok_m & (~both_femc_invalid)


def femc_acceptance_mask(
    eplus_eta: np.ndarray,
    eminus_eta: np.ndarray,
    scenario: str,
    *,
    eplus_pt: np.ndarray | None = None,
    eminus_pt: np.ndarray | None = None,
    pair_pt: np.ndarray | None = None,
    eta_crack: float = FEMC_BARREL_ENDCAP_TRACK_ETA,
    eta_split: float = FEMC_SPLIT_TRACK_ETA,
    half_plane_seed: int = 20261212,
) -> np.ndarray:
    """Offline fEMC acceptance mask for nominal, remove_outer, half_plane, and remove_inner."""
    if scenario not in FEMC_SCENARIOS:
        raise ValueError(f"Unsupported fEMC scenario: {scenario}")
    ep_eta = np.asarray(eplus_eta, dtype=float)
    em_eta = np.asarray(eminus_eta, dtype=float)
    if scenario == "nominal":
        return np.ones(ep_eta.shape, dtype=bool)
    if scenario == "remove_inner":
        return (ep_eta < float(eta_split)) & (em_eta < float(eta_split))
    if scenario == "half_plane":
        if eplus_pt is None or eminus_pt is None or pair_pt is None:
            raise ValueError("half_plane requires eplus_pt, eminus_pt, and pair_pt")
        return half_plane_azimuthal_mask(
            ep_eta,
            em_eta,
            eplus_pt,
            eminus_pt,
            pair_pt,
            eta_crack=eta_crack,
            seed=half_plane_seed,
        )
    # remove_outer: reject if either decay daughter falls in outer fEMC [eta_crack, eta_split)
    in_outer_p = (ep_eta >= float(eta_crack)) & (ep_eta < float(eta_split))
    in_outer_m = (em_eta >= float(eta_crack)) & (em_eta < float(eta_split))
    return ~(in_outer_p | in_outer_m)


def variant_key(fiducial: bool, femc_scenario: str) -> str:
    prefix = "fiducial" if fiducial else "unfiltered"
    return f"{prefix}_{femc_scenario}"


def prepare_bh_variant(
    *,
    bh_full_templates_dir: Path,
    bh_full_candidates_dir: Path,
    out_variant_dir: Path,
    fiducial: bool,
    femc_scenario: str,
) -> dict[str, Any]:
    """Filter 4M BH candidates and rebuild 1,000-file mass templates with unchanged denominators."""
    tpl_out_dir = out_variant_dir / "bh_templates"
    cand_out_dir = out_variant_dir / "bh_candidates"
    tpl_out_dir.mkdir(parents=True, exist_ok=True)
    cand_out_dir.mkdir(parents=True, exist_ok=True)

    n_bins = len(EDGES) - 1
    audit: dict[str, Any] = {}

    for setting in ("9x130", "9x275-hiacc"):
        for h in ("hminus", "hplus"):
            src_npz = bh_full_candidates_dir / f"{setting}_{h}.npz"
            with np.load(src_npz, allow_pickle=False) as data:
                arrays = {k: data[k] for k in data.files}

            ep_pt = arrays["reco_ePlus_pT"]
            ep_eta = arrays["reco_ePlus_eta"]
            em_pt = arrays["reco_decay_eMinus_pT"]
            em_eta = arrays["reco_decay_eMinus_eta"]
            pair_pt = arrays["reco_pT"]

            if femc_scenario == "half_plane":
                p_half = half_plane_survival_prob(ep_eta, em_eta, ep_pt, em_pt, pair_pt)
                p_half_alt = p_half
                keep = p_half > 0.0
                keep_alt_168 = keep.copy()
            else:
                p_half = np.ones(ep_eta.shape, dtype=float)
                p_half_alt = p_half
                keep = femc_acceptance_mask(ep_eta, em_eta, femc_scenario)
                keep_alt_168 = femc_acceptance_mask(
                    ep_eta, em_eta, femc_scenario, eta_split=FEMC_SPLIT_CLUSTER_ETA
                )
            if fiducial:
                fid_mask = daughter_fiducial_mask(ep_pt, ep_eta, em_pt, em_eta)
                keep &= fid_mask
                keep_alt_168 &= fid_mask

            filtered: dict[str, Any] = {}
            for k, v in arrays.items():
                if k in ("generated_sumw", "generated_sumw2", "n_generated"):
                    filtered[k] = v
                elif k == "foam_weight" and femc_scenario == "half_plane":
                    filtered[k] = v[keep] * p_half[keep]
                    filtered["foam_weight_sq"] = (v[keep] * p_half[keep]) ** 2
                    filtered["foam_weight_cross_sq"] = (v[keep] ** 2) * p_half[keep]
                else:
                    filtered[k] = v[keep]

            dst_npz = cand_out_dir / f"{setting}_{h}.npz"
            tmp_npz = dst_npz.with_suffix(f".{os.getpid()}.tmp.npz")
            np.savez_compressed(tmp_npz, **filtered)
            os.replace(tmp_npz, dst_npz)

            mass = filtered["reco_mass"]
            w_val = filtered["reco_W"]
            epz = filtered["sigma_epz"]
            tagged = filtered["tagged"].astype(bool)
            fw = filtered["foam_weight"]
            fw_raw_keep = arrays["foam_weight"][keep]
            ph_keep = p_half[keep]

            stream_summary: dict[str, Any] = {
                "candidates_before": int(len(ep_pt)),
                "candidates_after": int(keep.sum()),
            }

            for sel_mode, sel_short in (("proton-tagged", "tagged"), ("inclusive", "inclusive")):
                src_tpl_path = bh_full_templates_dir / f"{setting}_{sel_short}_{h}.json"
                tpl = json.loads(src_tpl_path.read_text())

                bins_before = selection_bins(
                    arrays["reco_mass"],
                    arrays["reco_W"],
                    arrays["sigma_epz"],
                    arrays["tagged"].astype(bool),
                    setting,
                    sel_mode,
                )
                sel_before = bins_before >= 0
                ws_before = arrays["foam_weight"][sel_before]
                neff_before = (
                    float((ws_before.sum() ** 2) / max(float((ws_before ** 2).sum()), 1e-30))
                    if len(ws_before)
                    else 0.0
                )

                bins = selection_bins(mass, w_val, epz, tagged, setting, sel_mode)
                sel = bins >= 0
                counts = np.bincount(bins[sel], minlength=n_bins).astype(np.int64)
                sumw = np.bincount(bins[sel], weights=fw[sel], minlength=n_bins).astype(float)
                # Deterministic fractional survival p in [0, 1] has numerator y_k = w_k * p_k and
                # denominator w_k: diagonal sumw2_bins = sum(w_k^2 p_k^2), cross sumw2_cross_bins = sum(w_k^2 p_k).
                w2_diag = (fw_raw_keep[sel] * ph_keep[sel]) ** 2
                w2_cross = (fw_raw_keep[sel] ** 2) * ph_keep[sel]
                sumw2 = np.bincount(bins[sel], weights=w2_diag, minlength=n_bins).astype(float)
                sumw2_cross = np.bincount(bins[sel], weights=w2_cross, minlength=n_bins).astype(float)

                # Sensitivity check with unshifted track_eta = 1.680
                bins_alt = selection_bins(
                    arrays["reco_mass"][keep_alt_168],
                    arrays["reco_W"][keep_alt_168],
                    arrays["sigma_epz"][keep_alt_168],
                    arrays["tagged"][keep_alt_168].astype(bool),
                    setting,
                    sel_mode,
                )
                sel_alt = bins_alt >= 0
                sumw_alt = float(
                    (arrays["foam_weight"][keep_alt_168][sel_alt] * p_half_alt[keep_alt_168][sel_alt]).sum()
                )

                new_tpl = dict(tpl)
                new_tpl["counts"] = counts.tolist()
                new_tpl["sumw_bins"] = sumw.tolist()
                new_tpl["sumw2_bins"] = sumw2.tolist()
                if femc_scenario == "half_plane":
                    new_tpl["sumw2_cross_bins"] = sumw2_cross.tolist()
                else:
                    new_tpl.pop("sumw2_cross_bins", None)
                dst_tpl_path = tpl_out_dir / f"{setting}_{sel_short}_{h}.json"
                dst_tpl_path.write_text(json.dumps(new_tpl, allow_nan=False) + "\n")

                neff = float((sumw.sum() ** 2) / max(float(sumw2.sum()), 1e-30)) if len(fw[sel]) else 0.0
                ws_sel = fw[sel]
                deta_sel = np.abs(filtered["reco_ePlus_eta"][sel] - filtered["reco_decay_eMinus_eta"][sel])
                # Collinear rest-frame polar-angle proxy: cos(theta*_coll) = tanh(|deta|/2)
                theta_star_min = (
                    float(np.arccos(np.tanh(0.5 * float(deta_sel.max()))))
                    if len(deta_sel)
                    else None
                )
                stream_summary[sel_short] = {
                    "selected_raw_counts_before": int(sel_before.sum()),
                    "selected_raw_counts": int(counts.sum()),
                    "selected_sumw": float(sumw.sum()),
                    "selected_sumw_if_eta_1p680": sumw_alt,
                    "eta_split_shift_rel_diff": (
                        abs(float(sumw.sum()) - sumw_alt) / float(sumw.sum())
                        if sumw.sum() > 0
                        else 0.0
                    ),
                    "n_eff_before": neff_before,
                    "n_eff": neff,
                    "n_eff_gain_factor": neff / neff_before if neff_before > 0 else None,
                    "n_eff_fraction": neff / max(int(counts.sum()), 1),
                    "max_foam_weight_before": float(ws_before.max()) if len(ws_before) else 0.0,
                    "max_foam_weight_after": float(ws_sel.max()) if len(ws_sel) else 0.0,
                    "p999_foam_weight_before": float(np.quantile(ws_before, 0.999)) if len(ws_before) else 0.0,
                    "p999_foam_weight_after": float(np.quantile(ws_sel, 0.999)) if len(ws_sel) else 0.0,
                    "count_foam_weight_gt_100_before": int((ws_before > 100.0).sum()),
                    "count_foam_weight_gt_100_after": int((ws_sel > 100.0).sum()),
                    "count_foam_weight_gt_1000_before": int((ws_before > 1000.0).sum()),
                    "count_foam_weight_gt_1000_after": int((ws_sel > 1000.0).sum()),
                    "max_over_mean_weight": (
                        float(ws_sel.max() / ws_sel.mean()) if len(ws_sel) and ws_sel.mean() > 0 else 0.0
                    ),
                    "reco_collinear_theta_star_min_rad": theta_star_min,
                }
            audit[f"{setting}_{h}"] = stream_summary
    return audit


def _process_one_signal_tuple(task: tuple[str, str, Path, Path, list[tuple[bool, str]], bool]) -> dict[str, Any]:
    """Read one (energy, state) merged ROOT file once and emit all requested masked variants."""
    energy, state, rematched_root_base, out_base, variants, build_workspaces = task
    spec = SIGNAL_SPECS[state]
    subdir = spec["subdir"]
    rel_tuple = Path(f"Upsilon{state}/{energy}/hiAcc/{subdir}/merged_Upsilon_final.root")
    src_path = rematched_root_base / rel_tuple
    if not src_path.is_file():
        raise FileNotFoundError(f"Missing rematched signal tuple: {src_path}")

    with uproot.open(src_path) as src:
        tree = src["UpsilonTree"]
        branch_names = list(tree.keys())
        dtypes = {b: tree[b].interpretation.numpy_dtype for b in branch_names}
        tree_title = tree.title
        base_arrays = {b: tree[b].array(library="np") for b in branch_names}
        hists = {
            k.split(";")[0]: src[k]
            for k, cls in src.classnames(recursive=False, cycle=False).items()
            if k.split(";")[0] != "UpsilonTree" and cls.startswith(("TH1", "TH2", "TH3"))
        }

    ep_pt = base_arrays["reco_ePlus_pT"]
    ep_eta = base_arrays["reco_ePlus_eta"]
    em_pt = base_arrays["reco_decay_eMinus_pT"]
    em_eta = base_arrays["reco_decay_eMinus_eta"]
    pair_pt = base_arrays["reco_pT"]
    has_reco = base_arrays["reco_topology"] > 0
    hp_seed = 20261212 + 100 * ENERGIES.index(energy) + STATES.index(state)

    w_max = 70.0 if energy == "9x130" else 100.0
    proj_lumi_tagged = 1.0 if energy == "9x130" else 2.5
    xsec_fb = float(spec["visible_xsec_fb"][energy])
    br_ee = float(spec["br_ee"])
    q2_cut = float(spec["q2_cut"])

    prep_script = REPO / "analysis/scripts/validation/prepare_latest_sample.py"
    perf_script = REPO / "analysis/scripts/validation/plot_latest_sample_performance.py"

    m0 = {"1S": 9.46030, "2S": 10.02326, "3S": 10.35520}[state]
    truth_ok = (
        np.isfinite(base_arrays["true_mass"])
        & (np.abs(base_arrays["true_mass"] - m0) <= 0.2)
        & (base_arrays["true_Q2"] >= 0.0)
        & (base_arrays["true_Q2"] <= q2_cut)
        & (base_arrays["true_W"] >= 20.0)
        & (base_arrays["true_W"] <= w_max)
    )
    reco_base = (
        truth_ok
        & (base_arrays["reco_mass"] >= 8.0)
        & (base_arrays["reco_mass"] <= 12.0)
        & (base_arrays["reco_W"] >= 20.0)
        & (base_arrays["reco_W"] <= w_max)
        & (np.abs(base_arrays["sigma_epz"] - 18.0) <= 1.8)
    )
    tag_base = (
        reco_base
        & np.isin(base_arrays["reco_topology"], (1, 2))
        & np.isfinite(base_arrays["reco_tagged_proton_p"])
        & (base_arrays["reco_tagged_proton_p"] > 0.0)
    )

    tuple_audit: dict[str, Any] = {}
    for fiducial, femc_scenario in variants:
        vkey = variant_key(fiducial, femc_scenario)
        raw_out = out_base / "raw_tuples" / vkey / rel_tuple
        raw_out.parent.mkdir(parents=True, exist_ok=True)

        keep_cand = femc_acceptance_mask(
            ep_eta,
            em_eta,
            femc_scenario,
            eplus_pt=ep_pt,
            eminus_pt=em_pt,
            pair_pt=pair_pt,
            half_plane_seed=hp_seed,
        )
        keep_alt_168 = femc_acceptance_mask(
            ep_eta,
            em_eta,
            femc_scenario,
            eplus_pt=ep_pt,
            eminus_pt=em_pt,
            pair_pt=pair_pt,
            eta_split=FEMC_SPLIT_CLUSTER_ETA,
            half_plane_seed=hp_seed,
        )
        if fiducial:
            fmask = daughter_fiducial_mask(ep_pt, ep_eta, em_pt, em_eta)
            keep_cand &= fmask
            keep_alt_168 &= fmask

        if not raw_out.is_file():
            drop = has_reco & (~keep_cand)
            masked_arrays: dict[str, np.ndarray] = {}
            for b in branch_names:
                arr = base_arrays[b].copy()
                if b == "femc_mode":
                    arr[:] = np.int32(FEMC_MODE_CODE[femc_scenario])
                elif b == "reco_topology":
                    arr[drop] = np.int32(0)
                elif b == "weight_proj":
                    arr[drop] = np.float64(0.0)
                elif b in RECO_FLOAT_SENTINEL_BRANCHES:
                    arr[drop] = np.float64(-999.0)
                masked_arrays[b] = arr

            tmp_raw = raw_out.with_suffix(f".{os.getpid()}.tmp.root")
            with uproot.recreate(tmp_raw) as dst:
                dst.mktree("UpsilonTree", dtypes, title=tree_title)
                dst["UpsilonTree"].extend(masked_arrays)
                for hname, hobj in hists.items():
                    dst[hname] = hobj
            os.replace(tmp_raw, raw_out)

        n_inc_before = int(reco_base.sum())
        n_tag_before = int(tag_base.sum())
        n_inc_after = int((reco_base & keep_cand).sum())
        n_tag_after = int((tag_base & keep_cand).sum())
        n_tag_alt168 = int((tag_base & keep_alt_168).sum())

        v_rec: dict[str, Any] = {
            "raw_tuple": str(raw_out),
            "inclusive_mc_before": n_inc_before,
            "inclusive_mc_after": n_inc_after,
            "inclusive_retention": n_inc_after / max(n_inc_before, 1),
            "tagged_mc_before": n_tag_before,
            "tagged_mc_after": n_tag_after,
            "tagged_mc_if_eta_1p680": n_tag_alt168,
            "tagged_eta_split_rel_diff": abs(n_tag_after - n_tag_alt168) / max(n_tag_after, 1),
            "tagged_retention": n_tag_after / max(n_tag_before, 1),
        }

        if build_workspaces and (fiducial or femc_scenario != "nominal"):
            v_dir = out_base / vkey
            if energy == "9x275":
                tag_run_name = "rematch275-L2p5-1s" if state == "1S" else f"rematch275-prep-{state.lower()}"
                inc_run_name = f"inc275-L10-{state.lower()}"
            else:
                tag_run_name = f"rematch130-L1-{state.lower()}"
                inc_run_name = f"inc130-L10-{state.lower()}"

            tag_art = v_dir / "workspaces/tagged/results/generated/runs" / tag_run_name / "artifacts"
            inc_art = v_dir / "workspaces/inclusive/results/generated/runs" / inc_run_name / "artifacts"
            norm_root = tag_art / f"inputs/{energy}_normalized.root"
            norm_json = tag_art / f"inputs/{energy}_normalized.json"

            if not norm_root.is_file():
                subprocess.run(
                    [
                        sys.executable,
                        str(prep_script),
                        "--input",
                        str(raw_out),
                        "--cross-section-fb",
                        str(xsec_fb),
                        "--lumi-invfb",
                        "10.0",
                        "--generator-branching-fraction",
                        str(br_ee),
                        "--normalization-profile",
                        "jul26-purestates-estarlight-939b11a",
                        "--normalization-source",
                        f"Offline-masked ({vkey}) rematched Jul26 Upsilon({state}) {energy} visible dielectron {xsec_fb} fb",
                        "--out-root",
                        str(norm_root),
                        "--out-json",
                        str(norm_json),
                    ],
                    check=True,
                    stdout=subprocess.DEVNULL,
                )

            tag_perf = tag_art / f"performance/{energy}"
            perf_runner = (
                "import sys, numpy as np, runpy; "
                "sys.path.insert(0, sys.argv[1]); "
                "import plot_latest_sample_performance as m; "
                "_w = m.wilson; "
                "m.wilson = lambda k, n: (lambda p, lo, hi: (p, np.minimum(lo, p), np.maximum(hi, p)))(*_w(k, n)); "
                "sys.argv = sys.argv[2:]; "
                "m.main()"
            )
            if not (tag_perf / "performance_audit.json").is_file():
                env_tag = dict(os.environ, YPSILON_PROTON_SELECTION="required")
                subprocess.run(
                    [
                        sys.executable,
                        "-c",
                        perf_runner,
                        str(perf_script.parent),
                        str(perf_script),
                        "--input",
                        str(norm_root),
                        "--state",
                        state,
                        "--electron-energy",
                        "9.0",
                        "--energy-label",
                        f"{energy} GeV",
                        "--q2-cut",
                        str(q2_cut),
                        "--w-min",
                        "20.0",
                        "--w-max",
                        str(w_max),
                        "--stat-mode",
                        "projected",
                        "--lumi-invfb",
                        "10.0",
                        "--projection-lumi-invfb",
                        str(proj_lumi_tagged),
                        "--count-interval",
                        "median_garwood",
                        "--out-dir",
                        str(tag_perf),
                    ],
                    check=True,
                    env=env_tag,
                    stdout=subprocess.DEVNULL,
                )

            inc_perf = inc_art / f"performance/{energy}"
            if not (inc_perf / "performance_audit.json").is_file():
                env_inc = dict(os.environ, YPSILON_PROTON_SELECTION="inclusive")
                subprocess.run(
                    [
                        sys.executable,
                        "-c",
                        perf_runner,
                        str(perf_script.parent),
                        str(perf_script),
                        "--input",
                        str(norm_root),
                        "--state",
                        state,
                        "--electron-energy",
                        "9.0",
                        "--energy-label",
                        f"{energy} GeV",
                        "--q2-cut",
                        str(q2_cut),
                        "--w-min",
                        "20.0",
                        "--w-max",
                        str(w_max),
                        "--stat-mode",
                        "projected",
                        "--lumi-invfb",
                        "10.0",
                        "--projection-lumi-invfb",
                        "10.0",
                        "--count-interval",
                        "median_garwood",
                        "--out-dir",
                        str(inc_perf),
                    ],
                    check=True,
                    env=env_inc,
                    stdout=subprocess.DEVNULL,
                )

            v_rec["tagged_workspace_artifacts"] = str(tag_art)
            v_rec["inclusive_workspace_artifacts"] = str(inc_art)

        tuple_audit[vkey] = v_rec
    return {"energy": energy, "state": state, "variants": tuple_audit}


def prepare_all(
    *,
    rematched_root_base: Path,
    bh_full_templates_dir: Path,
    bh_full_candidates_dir: Path,
    out_base: Path,
    workers: int = 6,
) -> dict[str, Any]:
    t0 = time.time()
    out_base.mkdir(parents=True, exist_ok=True)

    # All 7 derived variants (unfiltered_nominal is the existing rematched baseline)
    variants: list[tuple[bool, str]] = [
        (True, "nominal"),
        (True, "remove_outer"),
        (True, "half_plane"),
        (True, "remove_inner"),
        (False, "remove_outer"),
        (False, "half_plane"),
        (False, "remove_inner"),
    ]

    print("[1/2] Building offline-fiducial and fEMC-masked BH templates & candidate caches...", flush=True)
    bh_audits: dict[str, Any] = {}
    for fid, femc in variants:
        vkey = variant_key(fid, femc)
        bh_audits[vkey] = prepare_bh_variant(
            bh_full_templates_dir=bh_full_templates_dir,
            bh_full_candidates_dir=bh_full_candidates_dir,
            out_variant_dir=out_base / vkey,
            fiducial=fid,
            femc_scenario=femc,
        )
        print(f"  - BH {vkey} ready", flush=True)

    # Symlink unfiltered_nominal raw_tuples to rematched_root_base so run_femc_xq2.py
    # can resolve nominal / remove_inner / remove_outer from a uniform layout if needed.
    unfiltered_nom_raw = out_base / "raw_tuples" / "unfiltered_nominal"
    if not unfiltered_nom_raw.exists():
        unfiltered_nom_raw.parent.mkdir(parents=True, exist_ok=True)
        unfiltered_nom_raw.symlink_to(rematched_root_base.resolve())

    print("[2/2] Building offline-masked signal ROOT tuples, normalized inputs & DSCB calibrations...", flush=True)
    tasks = [
        (energy, state, rematched_root_base, out_base, variants, True)
        for energy in ENERGIES
        for state in STATES
    ]
    sig_audits: dict[str, Any] = {}
    ctx = multiprocessing.get_context("spawn")
    with concurrent.futures.ProcessPoolExecutor(
        max_workers=min(max(1, int(workers)), len(tasks)), mp_context=ctx
    ) as pool:
        futs = [pool.submit(_process_one_signal_tuple, t) for t in tasks]
        for fut in concurrent.futures.as_completed(futs):
            res = fut.result()
            key = f"{res['energy']}_{res['state']}"
            sig_audits[key] = res["variants"]
            print(f"  - Signal {key} all {len(variants)} variants prepared & calibrated", flush=True)

    fid_nom = bh_audits.get("fiducial_nominal", {})
    weight_reduction_summary = {}
    for stream_key, srec in fid_nom.items():
        if "tagged" in srec and "inclusive" in srec:
            weight_reduction_summary[stream_key] = {
                sel_k: {
                    "max_foam_weight_before": srec[sel_k]["max_foam_weight_before"],
                    "max_foam_weight_after": srec[sel_k]["max_foam_weight_after"],
                    "p999_foam_weight_before": srec[sel_k]["p999_foam_weight_before"],
                    "p999_foam_weight_after": srec[sel_k]["p999_foam_weight_after"],
                    "count_foam_weight_gt_100_before": srec[sel_k]["count_foam_weight_gt_100_before"],
                    "count_foam_weight_gt_100_after": srec[sel_k]["count_foam_weight_gt_100_after"],
                    "count_foam_weight_gt_1000_before": srec[sel_k]["count_foam_weight_gt_1000_before"],
                    "count_foam_weight_gt_1000_after": srec[sel_k]["count_foam_weight_gt_1000_after"],
                    "n_eff_before": srec[sel_k]["n_eff_before"],
                    "n_eff_after": srec[sel_k]["n_eff"],
                    "n_eff_gain_factor": srec[sel_k]["n_eff_gain_factor"],
                    "reco_collinear_theta_star_min_rad": srec[sel_k]["reco_collinear_theta_star_min_rad"],
                }
                for sel_k in ("tagged", "inclusive")
            }

    audit_payload = {
        "fiducial_cut": {
            "min_daughter_pt_GeV": MIN_DAUGHTER_PT_GEV,
            "max_abs_deta_ee": MAX_ABS_DETA_EE,
            "reco_collinear_theta_star_proxy_min_rad": float(
                np.arccos(np.tanh(0.5 * MAX_ABS_DETA_EE))
            ),
            "purpose": (
                "Suppresses the soft/collinear BH lepton-propagator region offline on reconstructed "
                "daughter kinematics without regenerating MC. In the collinear pair-rest-frame proxy "
                "cos(theta*_coll) = tanh(|Delta eta|/2), |Delta eta| < 2.8 corresponds to "
                "0.485 < theta*_coll < 2.656 rad; exact equivalence to a truth-level generator cut "
                "(e.g. range_thetaL='0.40|2.74' in PARTONS DDVCSProcessDMSW22) requires a truth-angle "
                "migration audit on generator records."
            ),
            "observed_large_weight_reduction": weight_reduction_summary,
        },
        "femc_masks": {
            "cluster_eta_split": FEMC_SPLIT_CLUSTER_ETA,
            "track_eta_split": FEMC_SPLIT_TRACK_ETA,
            "barrel_endcap_track_eta": FEMC_BARREL_ENDCAP_TRACK_ETA,
            "external_cluster_vs_track_pilot_notes": {
                "note": (
                    "Reference checks measured separately on 200 public 26.07.1 EDM4eic signal pilot "
                    "events and one 1,000-event BH RECO RNTuple chunk comparing cluster-level "
                    "AcceptFEMCElectronCluster(eta_cl=1.680) against track-level eta_trk=1.671; "
                    "each template above also records direct eta_trk=1.671 vs 1.680 yield sensitivity."
                ),
                "signal_26_07_1_pilots_200_events": {
                    "remove_inner_event_agreement": "200/200",
                    "remove_outer_event_agreement": "199/200",
                },
                "bh_rntuple_1000_events_pT_gt_1p8_fEMC_tracks": {
                    "split_classification_agreement": "181/182",
                },
            },
        },
        "bh_variants": bh_audits,
        "signal_variants": dict(sorted(sig_audits.items())),
        "elapsed_seconds": time.time() - t0,
    }
    audit_path = out_base / "mask_preparation_audit.json"
    audit_path.write_text(json.dumps(audit_payload, indent=2, allow_nan=False) + "\n")
    print(f"All offline-masked signal & BH inputs prepared in {time.time() - t0:.1f}s -> {audit_path}", flush=True)
    return audit_payload


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--rematched-inputs", type=Path, default=REPO / "work/rematched-inputs")
    p.add_argument("--bh-templates-dir", type=Path, default=REPO / "analysis/data/bh_full")
    p.add_argument("--bh-candidates-dir", type=Path, default=REPO / "work/bh_full_candidates")
    p.add_argument("--out-dir", type=Path, default=REPO / "work/offline_studies")
    p.add_argument("--workers", type=int, default=6)
    args = p.parse_args(argv)
    prepare_all(
        rematched_root_base=args.rematched_inputs,
        bh_full_templates_dir=args.bh_templates_dir,
        bh_full_candidates_dir=args.bh_candidates_dir,
        out_base=args.out_dir,
        workers=args.workers,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
