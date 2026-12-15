#!/usr/bin/env python3
"""Background-aware differential reoptimization (pT², |t| via pT², W, y) with BH + cross-state Υ.

Extends the preserved pure-state reoptimization engine without modifying its baseline
source files:
  - Evaluates reconstructed Bethe–Heitler continuum counts (weighted by EpIC TFoam
    weights and conditional benchmark cross sections, with configurable ``bh_scale``)
    and cross-state Υ(mS != nS) radiative-tail contamination inside each state's
    reconstructed mass window (comparing ±2σ vs ±3σ).
  - Incorporates ``B_total = B_BH + B_cross_Upsilon`` into the reconstructed-count
    Poisson forward model ``mu = R @ theta + feed_in + B_total`` for adaptive bin
    diagnostics, profile-likelihood intervals, and full S+B Poisson toy validation.
  - Runs shape-only, tail-only, combined, and BH-background-scale stress tests.
"""
from __future__ import annotations

from copy import deepcopy
import json
import math
import os
from pathlib import Path
import sys
from typing import Any

import numpy as np
import uproot

REPO = Path(__file__).resolve().parents[3]
QED_VALIDATION_PATH = REPO / "analysis/data/bh_pilot/qed_literature_validation.json"
_PAULI_2D_CACHE: dict[str, Any] | None = None


def _get_pauli_detector_2d_spec(proton_energy: float, proton_required: bool) -> dict[str, Any] | None:
    global _PAULI_2D_CACHE
    if _PAULI_2D_CACHE is None:
        if not QED_VALIDATION_PATH.is_file():
            _PAULI_2D_CACHE = {}
        else:
            raw = json.loads(QED_VALIDATION_PATH.read_text())
            _PAULI_2D_CACHE = (
                raw.get("identical_electron_pauli_checks_fiducial", {})
                .get("detector_selected_pauli_vs_w_and_mass", {})
            )
    if not _PAULI_2D_CACHE:
        return None
    rkey = "9x275_q2_lt_10_5bin" if float(proton_energy) > 200.0 else "9x130_q2_lt_10_3bin"
    reg = _PAULI_2D_CACHE.get(rkey)
    if not reg:
        return None
    skey = "proton_tagged" if proton_required else "inclusive"
    sub = reg.get(skey)
    if not sub or "ratio_2d_w_by_mass_0p5GeV" not in sub:
        return None
    return {
        "regime_key": rkey,
        "selection_key": skey,
        "w_edges": np.asarray(reg["w_edges_GeV"], dtype=float),
        "mass_edges": np.asarray(reg["mass_edges_0p5GeV"], dtype=float),
        "ratio_2d": np.asarray(sub["ratio_2d_w_by_mass_0p5GeV"], dtype=float),
    }
for sub in ("analysis/scripts", "analysis/workflow"):
    p = str(REPO / sub)
    if p not in sys.path:
        sys.path.insert(0, p)

from proton_selection import proton_branches, proton_selection_metadata, proton_tag_mask
from reoptimization.data import (
    STATE_DEFAULTS,
    cross_section_factor,
    integrated_flux,
    load_sample,
    observable_cross_section_scaling,
    state_settings,
)
from reoptimization.inference import (
    analyze,
    analyze_spectrum,
    exponential_integrals,
    fit_slope,
    poisson_unfold,
)
from reoptimization.response import (
    OBSERVABLES,
    _bin_indices,
    _edges,
    build_model,
    evaluate_edges,
    fit_reco_indices,
    optimize,
    reco_edges_for_fit,
    settings as response_settings,
)
from reoptimization.stress import (
    SLOPE_OBSERVABLES,
    STRESS_MODES,
    closure_result,
    propagate_status,
    validation_gates,
)

STATES = ("1S", "2S", "3S")


def load_bh_candidates(npz_path: Path) -> dict[str, Any]:
    with np.load(npz_path, allow_pickle=False) as data:
        out = {k: data[k] for k in data.files}
    out["generated_sumw"] = float(out["generated_sumw"])
    out["generated_sumw2"] = float(out["generated_sumw2"])
    out["n_generated"] = int(out["n_generated"])
    return out


def _bh_obs_array(cands: dict[str, Any], observable: str) -> tuple[np.ndarray, np.ndarray]:
    if observable in ("pt2", "abs_t_via_pt2"):
        pt = np.asarray(cands["reco_pT"], dtype=float)
        with np.errstate(invalid="ignore", over="ignore"):
            vals = pt * pt
        valid = np.isfinite(pt) & (pt >= 0.0) & np.isfinite(vals)
        return vals, valid
    if observable == "w":
        w = np.asarray(cands["reco_W"], dtype=float)
        return w, np.isfinite(w) & (w >= 0.0)
    if observable == "y":
        y = np.asarray(cands["reco_y"], dtype=float)
        return y, np.isfinite(y) & (y != -999.0)
    raise ValueError(f"Unsupported observable: {observable}")


def bh_reco_histogram(
    bh_streams: dict[str, dict[str, Any]],
    benchmark_rates: dict[str, dict[str, float]],
    state_cfg: dict[str, Any],
    config: dict[str, Any],
    observable: str,
    reco_edges: np.ndarray,
    fit_hi: float,
    *,
    proton_required: bool = True,
    bh_scale: float = 1.0,
) -> dict[str, Any]:
    """Compute weighted BH expectation and MC/integration uncertainties in ``reco_edges``."""
    state = state_settings(state_cfg)
    ee = float(config.get("electron_energy", 9.0))
    lumi = float(config["target_lumi_invfb"])
    w_min, w_max = map(float, config["w_range"])
    reco_width = float(config.get("reco_mass_window_sigma", 3.0))
    epz_center = float(config.get("sigma_epz_center", 2.0 * ee))
    epz_half = float(config.get("sigma_epz_halfwidth", 0.2 * ee))

    nr = len(reco_edges) - 1
    expected = np.zeros(nr, dtype=float)
    pauli_expected = np.zeros(nr, dtype=float)
    mc_var = np.zeros(nr, dtype=float)
    int_var = np.zeros(nr, dtype=float)
    raw_counts = np.zeros(nr, dtype=float)
    raw_counts_i = np.zeros(nr, dtype=np.int64)
    per_helicity = {}
    pauli_spec = _get_pauli_detector_2d_spec(float(config.get("proton_energy", 275.0)), proton_required)

    for h in ("hminus", "hplus"):
        cands = bh_streams[h]
        rate = benchmark_rates[h]
        sigma_pb = float(rate["cross_section_pb"]) * float(bh_scale)
        err_pb = float(rate["integration_uncertainty_pb"]) * float(bh_scale)
        gen_w = float(cands["generated_sumw"])
        gen_w2 = float(cands["generated_sumw2"])

        mass = np.asarray(cands["reco_mass"], dtype=float)
        w = np.asarray(cands["reco_W"], dtype=float)
        epz = np.asarray(cands["sigma_epz"], dtype=float)
        pt = np.asarray(cands["reco_pT"], dtype=float)
        fw = np.asarray(cands["foam_weight"], dtype=float)
        fw_sq = (
            np.asarray(cands["foam_weight_sq"], dtype=float)
            if "foam_weight_sq" in cands
            else fw ** 2
        )
        fw_cross_sq = (
            np.asarray(cands["foam_weight_cross_sq"], dtype=float)
            if "foam_weight_cross_sq" in cands
            else fw_sq
        )
        obs_vals, obs_ok = _bh_obs_array(cands, observable)

        keep = (
            np.isfinite(mass)
            & np.isfinite(w)
            & np.isfinite(epz)
            & np.isfinite(pt)
            & (pt >= 0.0)
            & (np.abs(mass - state["mass"]) <= reco_width * state["sigma"])
            & (np.abs(epz - epz_center) <= epz_half)
            & (w >= w_min)
            & (w <= w_max)
            & obs_ok
        )
        if proton_required:
            keep &= np.asarray(cands["tagged"]) == 1

        ri = _bin_indices(obs_vals, reco_edges, fit_hi)
        ri[~keep] = -1
        sel = (ri >= 0) & (ri < nr)
        c_h = np.bincount(ri[sel], minlength=nr).astype(np.int64)
        sw = np.bincount(ri[sel], weights=fw[sel], minlength=nr).astype(float)
        sw2 = np.bincount(ri[sel], weights=fw_sq[sel], minlength=nr).astype(float)
        sw2_cross = np.bincount(ri[sel], weights=fw_cross_sq[sel], minlength=nr).astype(float)

        if pauli_spec is not None and np.any(sel):
            we = pauli_spec["w_edges"]
            me = pauli_spec["mass_edges"]
            r2d = pauli_spec["ratio_2d"]
            wi = np.clip(np.searchsorted(we, w[sel], side="right") - 1, 0, len(we) - 2)
            mi = np.clip(np.searchsorted(me, mass[sel], side="right") - 1, 0, len(me) - 2)
            sw_pauli = np.bincount(ri[sel], weights=fw[sel] * r2d[wi, mi], minlength=nr).astype(float)
        else:
            sw_pauli = sw

        eff = sw / gen_w
        eff_pauli = sw_pauli / gen_w
        if "foam_weight_cross_sq" in cands:
            eff_var = np.maximum(0.0, (sw2 - 2.0 * eff * sw2_cross + (eff ** 2) * gen_w2) / (gen_w ** 2))
        else:
            eff_var = ((1.0 - eff) ** 2 * sw2 + eff**2 * np.maximum(0.0, gen_w2 - sw2)) / (gen_w**2)
        exposure = 0.5 * lumi * 1000.0  # pb^-1 per helicity
        ev_h = exposure * sigma_pb * eff
        ev_pauli_h = exposure * sigma_pb * eff_pauli
        var_mc_h = (exposure * sigma_pb) ** 2 * eff_var
        var_int_h = (exposure * err_pb * eff) ** 2

        expected += ev_h
        pauli_expected += ev_pauli_h
        mc_var += var_mc_h
        int_var += var_int_h
        raw_counts_i += c_h
        per_helicity[h] = {
            "raw_counts": c_h.tolist(),
            "expected": ev_h.tolist(),
            "mc_error": np.sqrt(var_mc_h).tolist(),
            "sigma_pb_scaled": sigma_pb,
        }

    return {
        "expected": expected,
        "pauli_detector_expected": pauli_expected,
        "mc_error": np.sqrt(mc_var),
        "integration_error": np.sqrt(int_var),
        "raw_counts": raw_counts_i,
        "bh_scale": float(bh_scale),
        "mass_window_GeV": [
            float(state["mass"] - reco_width * state["sigma"]),
            float(state["mass"] + reco_width * state["sigma"]),
        ],
        "per_helicity": per_helicity,
    }


def load_raw_reco_arrays(norm_root_path: Path, target_lumi: float) -> dict[str, np.ndarray]:
    """Load reconstructed branches and target-scaled event weights for cross-state feed checks."""
    branches = [
        "weight",
        "reco_mass",
        "reco_W",
        "reco_pT",
        "reco_y",
        "sigma_epz",
    ] + list(proton_branches())
    with uproot.open(norm_root_path) as src:
        norm = __import__("json").loads(str(src["framework_normalization"]))
        source_lumi = float(norm["luminosity_invfb"])
        tree = src["UpsilonTree"]
        avail = [b for b in branches if b in tree.keys()]
        arrays = {b: np.asarray(tree[b].array(library="np"), dtype=np.float64) for b in avail}
    arrays["target_weight"] = arrays["weight"] * (float(target_lumi) / source_lumi)
    arrays["proton_ok"] = proton_tag_mask(arrays)
    return arrays


def cross_state_reco_histogram(
    other_reco: dict[str, dict[str, np.ndarray]],
    target_state: str,
    state_cfg: dict[str, Any],
    config: dict[str, Any],
    observable: str,
    reco_edges: np.ndarray,
    fit_hi: float,
) -> dict[str, Any]:
    """Expected counts from Υ(mS != target_state) entering target_state's mass window."""
    state = state_settings(state_cfg)
    ee = float(config.get("electron_energy", 9.0))
    w_min, w_max = map(float, config["w_range"])
    reco_width = float(config.get("reco_mass_window_sigma", 3.0))
    epz_center = float(config.get("sigma_epz_center", 2.0 * ee))
    epz_half = float(config.get("sigma_epz_halfwidth", 0.2 * ee))

    nr = len(reco_edges) - 1
    total = np.zeros(nr, dtype=float)
    by_state = {}
    for s, arr in other_reco.items():
        if s == target_state:
            continue
        mass = arr["reco_mass"]
        w = arr["reco_W"]
        epz = arr["sigma_epz"]
        pt = arr["reco_pT"]
        wt = arr["target_weight"]
        obs_vals, obs_ok = _bh_obs_array(arr, observable)

        keep = (
            arr["proton_ok"]
            & np.isfinite(mass)
            & np.isfinite(w)
            & np.isfinite(epz)
            & np.isfinite(pt)
            & (pt >= 0.0)
            & (np.abs(mass - state["mass"]) <= reco_width * state["sigma"])
            & (np.abs(epz - epz_center) <= epz_half)
            & (w >= w_min)
            & (w <= w_max)
            & obs_ok
        )
        ri = _bin_indices(obs_vals, reco_edges, fit_hi)
        ri[~keep] = -1
        sel = (ri >= 0) & (ri < nr)
        hist = np.bincount(ri[sel], weights=wt[sel], minlength=nr).astype(float)
        total += hist
        by_state[s] = hist.tolist()

    return {"expected": total, "by_state": by_state}


def _augment_model_with_background(model: dict[str, Any], bkg_reco: np.ndarray) -> dict[str, Any]:
    """Return a copy of a fine or coarse response model with additive background included."""
    out = deepcopy(model)
    bkg = np.asarray(bkg_reco, dtype=float)
    out["signal_only_feed_in"] = np.asarray(out["feed_in"], dtype=float).copy()
    out["signal_only_reco_expected"] = np.asarray(out["reco_expected"], dtype=float).copy()
    out["external_background"] = bkg.copy()
    out["feed_in"] = out["signal_only_feed_in"] + bkg
    out["reco_expected"] = out["signal_only_reco_expected"] + bkg
    if "coarse" in out:
        out["coarse"] = _augment_model_with_background(out["coarse"], bkg)
    return out


def _build_bh_stress_tests(
    sample: dict[str, Any],
    observable: str,
    edges: list[float],
    config: dict[str, Any],
    train_aug: dict[str, Any],
    val_aug: dict[str, Any],
    inference: dict[str, Any],
    bh_reco: np.ndarray,
    cross_reco: np.ndarray,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Run standard shape/tail/combined stress tests (preserving B_total) plus BH-scale stress."""
    tilts = config.get("shape_stress_tilts", [-1.0, 1.0])
    scales = config.get("feed_in_stress_scales", [0.5, 1.5])
    sd = inference.get("coarse", {}).get("sampling_sd", [])
    bkg_total = bh_reco + cross_reco
    sig_val_feed = np.asarray(val_aug["signal_only_feed_in"], dtype=float)
    val_reco_tot = np.asarray(val_aug["reco_expected"], dtype=float)

    stresses = []
    for mode in STRESS_MODES:
        if mode == "tail_only":
            for scale in scales:
                means = val_reco_tot + (float(scale) - 1.0) * sig_val_feed
                ref = val_aug["coarse"]["truth_expected"]
                case: dict[str, Any] = {
                    "kind": mode,
                    "scale": float(scale),
                    "normalization": {
                        "in_range_truth_unchanged": True,
                        "feed_in_expected_before": float(sig_val_feed.sum()),
                        "feed_in_expected_after": float(scale * sig_val_feed.sum()),
                        "external_background_fixed": float(bkg_total.sum()),
                        "feed_in_scale": float(scale),
                    },
                    "applicability": (
                        "APPLICABLE"
                        if sig_val_feed.sum() > 0
                        else "NO_FEED_IN_WITHIN_CONFIGURED_TRUTH_FIDUCIAL"
                    ),
                    "truth_expected": val_aug["truth_expected"],
                    "reco_expected": means,
                }
                case["coarse_closure"] = closure_result(train_aug["coarse"], means, ref, sd)
                if observable in SLOPE_OBSERVABLES:
                    case["fit"] = fit_slope(train_aug, means, config)
                stresses.append(case)
        else:
            for tilt in tilts:
                shifted = build_model(
                    sample, observable, edges, config, split="test",
                    shape_tilt=float(tilt), shape_mode=mode,
                )
                means = np.asarray(shifted["reco_expected"], dtype=float) + bkg_total
                case = {
                    "kind": mode,
                    "normalization": shifted["metadata"],
                    "truth_expected": shifted["truth_expected"],
                    "reco_expected": means,
                }
                if observable in SLOPE_OBSERVABLES:
                    case.update(tilt_GeVminus2=float(tilt), tilt_units="GeV^-2")
                else:
                    case.update(tilt_dimensionless=float(tilt), tilt_units="dimensionless")
                case["coarse_closure"] = closure_result(
                    train_aug["coarse"], means, shifted["coarse"]["truth_expected"], sd
                )
                if observable in SLOPE_OBSERVABLES:
                    case["fit"] = fit_slope(train_aug, means, config)
                stresses.append(case)

    # Dedicated BH continuum normalization-uncertainty stress (±10% and ±5%)
    bh_stresses = []
    nom_b = inference.get("slope", {}).get("b")
    for bh_factor in (0.90, 0.95, 1.05, 1.10):
        means = val_reco_tot + (bh_factor - 1.0) * bh_reco
        ref = val_aug["coarse"]["truth_expected"]
        item: dict[str, Any] = {
            "bh_factor": bh_factor,
            "bh_total_shifted": float((bh_factor * bh_reco).sum()),
            "coarse_closure": closure_result(train_aug["coarse"], means, ref, sd),
        }
        if observable in SLOPE_OBSERVABLES:
            f_res = fit_slope(train_aug, means, config)
            item["fit_status"] = f_res.get("status")
            item["b"] = f_res.get("b")
            item["b_shift"] = (
                float(f_res["b"] - nom_b)
                if (f_res.get("b") is not None and nom_b is not None)
                else None
            )
        bh_stresses.append(item)

    return stresses, bh_stresses


def run_differential_with_bh(
    base_config: dict[str, Any],
    signal_inputs: dict[str, Path],
    bh_streams: dict[str, dict[str, Any]],
    benchmark_rates: dict[str, dict[str, float]],
    *,
    target_lumi_invfb: float,
    reco_mass_window_sigma: float = 3.0,
    bh_scale: float = 1.0,
    observables: tuple[str, ...] = ("pt2", "abs_t_via_pt2", "w", "y"),
    states: tuple[str, ...] = STATES,
    proton_required: bool = True,
    n_toys: int | None = None,
) -> dict[str, Any]:
    """Run full adaptive bin optimization + S+B inference + validation across states & observables."""
    cfg = deepcopy(base_config)
    cfg["target_lumi_invfb"] = float(target_lumi_invfb)
    cfg["reco_mass_window_sigma"] = float(reco_mass_window_sigma)
    cfg["requested_observables"] = list(observables)
    if n_toys is not None:
        cfg["inference"]["n_toys"] = int(n_toys)
        cfg["inference"]["n_coverage_toys"] = int(n_toys)
        cfg["inference"]["n_response_bootstrap"] = min(
            int(cfg["inference"].get("n_response_bootstrap", 200)), max(80, int(n_toys) // 4)
        )
        cfg["inference"]["n_model_toys"] = min(
            int(cfg["inference"].get("n_model_toys", 500)), max(200, int(n_toys) // 2)
        )

    prev_sel = os.environ.get("YPSILON_PROTON_SELECTION")
    os.environ["YPSILON_PROTON_SELECTION"] = "required" if proton_required else "inclusive"
    try:
        samples = {s: load_sample(signal_inputs[s], cfg["states"][s], cfg) for s in STATES}
        raw_reco = {s: load_raw_reco_arrays(signal_inputs[s], target_lumi_invfb) for s in STATES}
    finally:
        if prev_sel is None:
            os.environ.pop("YPSILON_PROTON_SELECTION", None)
        else:
            os.environ["YPSILON_PROTON_SELECTION"] = prev_sel

    cases: dict[str, dict[str, Any]] = {}
    summary_rows: list[dict[str, Any]] = []

    for s in states:
        cases[s] = {}
        scfg = cfg["states"][s]
        sample = samples[s]
        for obs in observables:
            if obs in sample["metadata"].get("unavailable_observables", {}):
                reason = sample["metadata"]["unavailable_observables"][obs]
                cases[s][obs] = {"status": "UNAVAILABLE_OBSERVABLE", "reason": reason}
                continue

            opt = optimize(sample, obs, cfg)
            if opt["selected_edges"] is None:
                entry = {
                    "state": s,
                    "observable": obs,
                    "status": opt["status"],
                    "overall_status": opt["status"],
                    "optimization": {k: v for k, v in opt.items() if k != "candidates"},
                }
                cases[s][obs] = entry
                summary_rows.append(
                    {
                        "state": s,
                        "observable": obs,
                        "reco_mass_window_sigma": reco_mass_window_sigma,
                        "bh_scale": bh_scale,
                        "overall_status": opt["status"],
                        "n_bins": 0,
                        "signal_reco_in_fit": 0.0,
                        "bh_reco_in_fit": 0.0,
                        "cross_state_reco_in_fit": 0.0,
                        "b_slope": None,
                        "b_low": None,
                        "b_high": None,
                    }
                )
                continue

            edges = opt["selected_edges"]
            obs_cfg = response_settings(cfg, obs)
            reco_edges = reco_edges_for_fit(edges, obs_cfg)
            fit_hi = float(edges[-1])
            fit_idx = fit_reco_indices(reco_edges, [float(edges[0]), fit_hi])

            bh_info = bh_reco_histogram(
                bh_streams,
                benchmark_rates,
                scfg,
                cfg,
                obs,
                reco_edges,
                fit_hi,
                proton_required=proton_required,
                bh_scale=bh_scale,
            )
            cross_info = cross_state_reco_histogram(
                raw_reco, s, scfg, cfg, obs, reco_edges, fit_hi
            )
            bh_vec = bh_info["expected"]
            cross_vec = cross_info["expected"]
            bkg_vec = bh_vec + cross_vec

            train_sig = build_model(sample, obs, edges, cfg, split="train")
            val_sig = build_model(sample, obs, edges, cfg, split="test")
            train_aug = _augment_model_with_background(train_sig, bkg_vec)
            val_aug = _augment_model_with_background(val_sig, bkg_vec)

            sig_in_fit = np.asarray(val_sig["coarse"]["reco_expected"], dtype=float)[fit_idx]
            bh_in_fit = bh_vec[fit_idx]
            cross_in_fit = cross_vec[fit_idx]
            tot_in_fit = sig_in_fit + bh_in_fit + cross_in_fit

            entry = {
                "state": s,
                "observable": obs,
                "selected_edges": edges,
                "reco_edges": reco_edges.tolist(),
                "fit_reco_indices": fit_idx.tolist(),
                "background_summary": {
                    "reco_mass_window_sigma": float(reco_mass_window_sigma),
                    "mass_window_GeV": bh_info["mass_window_GeV"],
                    "bh_scale": float(bh_scale),
                    "signal_reco_all_model_bins": val_sig["coarse"]["reco_expected"].tolist(),
                    "bh_reco_all_model_bins": bh_vec.tolist(),
                    "bh_mc_error_all_model_bins": bh_info["mc_error"].tolist(),
                    "bh_integration_error_all_model_bins": bh_info["integration_error"].tolist(),
                    "bh_raw_counts_all_model_bins": bh_info["raw_counts"].tolist(),
                    "cross_state_reco_all_model_bins": cross_vec.tolist(),
                    "cross_state_by_source": cross_info["by_state"],
                    "signal_in_fit_total": float(sig_in_fit.sum()),
                    "bh_in_fit_total": float(bh_in_fit.sum()),
                    "cross_state_in_fit_total": float(cross_in_fit.sum()),
                    "s_over_s_plus_b_per_fit_bin": np.divide(
                        sig_in_fit, tot_in_fit, out=np.zeros_like(sig_in_fit), where=tot_in_fit > 0
                    ).tolist(),
                    "s_over_sqrt_s_plus_b_per_fit_bin": np.divide(
                        sig_in_fit,
                        np.sqrt(np.maximum(tot_in_fit, 0.0)),
                        out=np.zeros_like(sig_in_fit),
                        where=tot_in_fit > 0,
                    ).tolist(),
                },
            }

            if obs in SLOPE_OBSERVABLES:
                inf = analyze(train_aug, val_aug, cfg)
                finer_cfg = deepcopy(cfg)
                finer_cfg.setdefault("observables", {}).setdefault(obs, {})["fine_truth_step"] = (
                    obs_cfg["fine_truth_step"] / 2.0
                )
                finer_train = _augment_model_with_background(
                    build_model(sample, obs, edges, finer_cfg, split="train"), bkg_vec
                )
                entry["fine_cell_check"] = {
                    "fine_truth_step": obs_cfg["fine_truth_step"] / 2.0,
                    "fit": fit_slope(finer_train, val_aug["reco_expected"], finer_cfg),
                }
            else:
                inf = analyze_spectrum(train_aug, val_aug, cfg)

            entry["inference"] = inf
            stresses, bh_stresses = _build_bh_stress_tests(
                sample, obs, edges, cfg, train_aug, val_aug, inf, bh_vec, cross_vec
            )
            entry["stress_tests"] = stresses
            entry["bh_normalization_stress"] = bh_stresses

            bh_pauli_vec = np.asarray(bh_info.get("pauli_detector_expected", bh_vec), dtype=float)
            sd_nom = inf.get("coarse", {}).get("sampling_sd", [])
            val_reco_tot = np.asarray(val_aug["reco_expected"], dtype=float)
            means_pauli = val_reco_tot + (bh_pauli_vec - bh_vec)
            cc_pauli = closure_result(
                train_aug["coarse"], means_pauli, val_aug["coarse"]["truth_expected"], sd_nom
            )
            pulls_p = [
                abs(float(x))
                for x in (cc_pauli.get("bias_over_nominal_sampling_sd") or [])
                if x is not None and np.isfinite(x)
            ]
            pauli_stress: dict[str, Any] = {
                "bh_in_fit_nominal": float(bh_vec[fit_idx].sum()),
                "bh_in_fit_pauli_detector": float(bh_pauli_vec[fit_idx].sum()),
                "effective_pauli_ratio_in_fit": (
                    float(bh_pauli_vec[fit_idx].sum() / bh_vec[fit_idx].sum())
                    if bh_vec[fit_idx].sum() > 0
                    else 1.0
                ),
                "max_abs_pull": max(pulls_p) if pulls_p else None,
                "bias_over_nominal_sampling_sd": cc_pauli.get("bias_over_nominal_sampling_sd"),
                "relative_bias": cc_pauli.get("relative_bias"),
            }
            if obs in SLOPE_OBSERVABLES:
                f_pauli = fit_slope(train_aug, means_pauli, cfg)
                nom_b = inf.get("slope", {}).get("b")
                pauli_stress["fit_status"] = f_pauli.get("status")
                pauli_stress["b"] = f_pauli.get("b")
                pauli_stress["b_shift"] = (
                    float(f_pauli["b"] - nom_b)
                    if (f_pauli.get("b") is not None and nom_b is not None)
                    else None
                )
            entry["pauli_detector_exchange_stress"] = pauli_stress
            validation_gates(entry, cfg)

            # Attach physical cross-section scaling (pb or pb/GeV^2)
            scaling = observable_cross_section_scaling(cfg, scfg, obs, edges)
            factors = np.asarray(scaling["factors"], dtype=float)
            entry["cross_section_scaling"] = scaling
            if obs in SLOPE_OBSERVABLES:
                sl = entry["inference"].get("slope", {})
                cs_factor = cross_section_factor(cfg, scfg)
                amp = sl.get("amplitude")
                entry["physics_summary"] = {
                    "b_slope_GeVminus2": sl.get("b"),
                    "b_interval_low": sl.get("interval_low"),
                    "b_interval_high": sl.get("interval_high"),
                    "b_err_low": (
                        float(sl["b"] - sl["interval_low"])
                        if (sl.get("b") is not None and sl.get("interval_low") is not None)
                        else None
                    ),
                    "b_err_high": (
                        float(sl["interval_high"] - sl["b"])
                        if (sl.get("b") is not None and sl.get("interval_high") is not None)
                        else None
                    ),
                    "amplitude_pb_per_GeV2": float(amp * cs_factor) if amp is not None else None,
                    "coarse_points_pb_per_GeV2": (
                        (np.asarray(entry["inference"]["coarse"]["fitted_truth"]) * factors).tolist()
                        if entry["inference"].get("coarse", {}).get("fitted_truth") is not None
                        else None
                    ),
                    "coarse_sampling_lower_pb_per_GeV2": (
                        (np.asarray(entry["inference"]["coarse"]["toy_lower"]) * factors).tolist()
                        if entry["inference"].get("coarse", {}).get("toy_lower") is not None
                        else None
                    ),
                    "coarse_sampling_upper_pb_per_GeV2": (
                        (np.asarray(entry["inference"]["coarse"]["toy_upper"]) * factors).tolist()
                        if entry["inference"].get("coarse", {}).get("toy_upper") is not None
                        else None
                    ),
                }
            else:
                bins_int = entry["inference"].get("bin_intervals", [])
                entry["physics_summary"] = {
                    "units": scaling["units"],
                    "points": [
                        {
                            "bin_low": float(edges[b["bin"]]),
                            "bin_high": float(edges[b["bin"] + 1]),
                            "value": float(b["truth_yield"] * factors[b["bin"]]),
                            "lower": (
                                float(b["interval_low"] * factors[b["bin"]])
                                if b.get("interval_low") is not None
                                else None
                            ),
                            "upper": (
                                float(b["interval_high"] * factors[b["bin"]])
                                if b.get("interval_high") is not None
                                else None
                            ),
                            "status": b.get("status"),
                        }
                        for b in bins_int
                    ],
                }

            cases[s][obs] = entry
            sl = entry["inference"].get("slope", {})
            summary_rows.append(
                {
                    "state": s,
                    "observable": obs,
                    "reco_mass_window_sigma": float(reco_mass_window_sigma),
                    "bh_scale": float(bh_scale),
                    "overall_status": entry["overall_status"],
                    "component_validation": entry.get("component_validation"),
                    "failed_checks": entry.get("failed_checks", []),
                    "n_bins": len(edges) - 1,
                    "edges": edges,
                    "signal_reco_in_fit": float(sig_in_fit.sum()),
                    "bh_reco_in_fit": float(bh_in_fit.sum()),
                    "cross_state_reco_in_fit": float(cross_in_fit.sum()),
                    "b_slope": sl.get("b") if obs in SLOPE_OBSERVABLES else None,
                    "b_low": sl.get("interval_low") if obs in SLOPE_OBSERVABLES else None,
                    "b_high": sl.get("interval_high") if obs in SLOPE_OBSERVABLES else None,
                }
            )

    return {
        "target_lumi_invfb": float(target_lumi_invfb),
        "electron_energy": float(cfg["electron_energy"]),
        "proton_energy": float(cfg["proton_energy"]),
        "reco_mass_window_sigma": float(reco_mass_window_sigma),
        "bh_scale": float(bh_scale),
        "proton_required": bool(proton_required),
        "summary": summary_rows,
        "cases": cases,
    }
