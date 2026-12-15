#!/usr/bin/env python3
"""Filtered disjoint-template W_gp cross-section extraction closure test for Υ(1S) -> e+e-.

Implements the independent post-fiducial-cut W validation study:
  1. Splits the filtered 4,000-file (4,000,000-event) BH sample within each helicity
     (hminus, hplus) into strictly disjoint 500-chunk even vs 500-chunk odd generator
     sets, each normalized by its own pre-selection generated_sumw / generated_sumw2
     denominator, and splits filtered signal tuples into disjoint training vs held-out halves.
  2. Evaluates two sideband-constrained 3-state + BH extraction architectures:
     (a) Joint (W_reco, m_ee) 3-state + sideband BH response-folded Poisson fit.
     (b) Two-step per-W-bin 3-state + parametric sideband continuum mass fit followed
         by Fisher-covariance propagation of the extracted Υ(1S) signal yields into
         nonnegative response unfolding.
  3. Swaps calibration and validation halves (A -> B and B -> A), stresses with
     independently distorted continuum mass slopes, curvatures, smoothing bandwidths,
     and W-dependent BH normalizations, and runs 400 Poisson pseudo-experiments
     reporting per-bin bias, profile coverage, and zero-boundary failure fractions.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import sys
from typing import Any

import numpy as np
from scipy.optimize import brentq, least_squares, minimize
import uproot

REPO = Path(__file__).resolve().parents[3]
for sub in ("", "analysis/scripts", "analysis/scripts/background", "plotting"):
    p = str(REPO / sub) if sub else str(REPO)
    if p not in sys.path:
        sys.path.insert(0, p)

from analysis.scripts.background.differential_bh import load_bh_candidates
from analysis.scripts.background.mass_fit_bh import continuum_probabilities
from analysis.scripts.background.prepare_offline_fiducial_and_femc import (
    MAX_ABS_DETA_EE,
    MIN_DAUGHTER_PT_GEV,
    daughter_fiducial_mask,
)
from analysis.scripts.background.project_bh import BENCHMARK, MASS_EDGES, inspect_template
from analysis.scripts.background.w_bh import ratio_covariance
from analysis.scripts.background.w_closure import fold_mass_shapes
from analysis.scripts.background.w_mass_fit import (
    DEFAULT_BANDWIDTH_GEV,
    fit_mixture,
    poisson_deviance,
    profile_deviance,
    profile_interval,
    smooth_background,
)
from analysis.scripts.reoptimization.data import (
    STATE_DEFAULTS,
    TRUTH_BLOCK,
    observable_cross_section_scaling,
)
from analysis.scripts.validation.plot_latest_sample_performance import selection_masks
from analysis.workflow.proton_selection import (
    PROTON_BRANCHES,
    proton_selection_metadata,
    proton_tag_mask,
)
from production.bh_template import selection_bins

STATES = ("1S", "2S", "3S")
MASS_EDGES_50 = MASS_EDGES[::2]
QED_VALIDATION_PATH = REPO / "analysis/data/bh_pilot/qed_literature_validation.json"
BRANCHES = (
    *TRUTH_BLOCK,
    "reco_W",
    "reco_mass",
    "sigma_epz",
    "reco_pT",
    "reco_ePlus_pT",
    "reco_ePlus_eta",
    "reco_decay_eMinus_pT",
    "reco_decay_eMinus_eta",
    *PROTON_BRANCHES,
)


def _require_tagged_proton_selection_env() -> None:
    meta = proton_selection_metadata()
    if meta["mode"] != "required":
        raise ValueError(
            f"w_fiducial_closure evaluates proton-tagged BH templates and rejects "
            f"YPSILON_PROTON_SELECTION={meta['mode']!r} (must be 'required')"
        )


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def build_disjoint_bh_w_mass_halves(
    template_paths: dict[str, Path],
    candidate_npz_paths: dict[str, Path],
    rates_e: dict[str, Any],
    setting: str,
    w_edges: np.ndarray,
    luminosity_invfb: float,
    mass_center_1s: float,
    mass_halfwidth_1s: float,
    *,
    max_chunk_index: int | None = None,
) -> dict[str, Any]:
    """Split filtered BH into disjoint even/odd chunk halves with separate denominators."""
    w_edges = np.asarray(w_edges, dtype=float)
    n_w = len(w_edges) - 1
    n_m = len(MASS_EDGES_50) - 1

    halves_out: dict[str, Any] = {}
    chunk_sets: dict[str, dict[int, set[int]]] = {}

    for parity, pname in ((0, "even_A"), (1, "odd_B")):
        exp_grid = np.zeros((n_w, n_m), dtype=float)
        var_grid = np.zeros((n_w, n_m), dtype=float)
        exp_win = np.zeros(n_w, dtype=float)
        var_win = np.zeros(n_w, dtype=float)
        raw_grid_by_h: dict[str, list[list[int]]] = {}
        denom_by_h: dict[str, dict[str, Any]] = {}

        for h in ("hminus", "hplus"):
            tpl = json.loads(template_paths[h].read_text())
            by_id = inspect_template(tpl)
            p_ids = sorted(
                i
                for i in by_id
                if (i % 2) == parity and (max_chunk_index is None or i < int(max_chunk_index))
            )
            if not p_ids:
                raise ValueError(f"Empty chunk split for {setting} {h} parity {parity}")
            chunk_sets.setdefault(h, {})[parity] = set(p_ids)

            G_p = float(sum(by_id[i]["generated_sumw"] for i in p_ids))
            Vg_p = float(sum(by_id[i]["generated_sumw2"] for i in p_ids))
            ngen_p = int(sum(by_id[i]["n_generated"] for i in p_ids))

            cands = load_bh_candidates(candidate_npz_paths[h])
            cidx = np.asarray(cands["chunk_index"], dtype=np.int64)
            fid_ok = daughter_fiducial_mask(
                cands["reco_ePlus_pT"],
                cands["reco_ePlus_eta"],
                cands["reco_decay_eMinus_pT"],
                cands["reco_decay_eMinus_eta"],
            )
            bins_25 = selection_bins(
                cands["reco_mass"],
                cands["reco_W"],
                cands["sigma_epz"],
                cands["tagged"].astype(bool),
                setting,
                "proton-tagged",
            )
            sel = (bins_25 >= 0) & fid_ok & ((cidx % 2) == parity)
            if max_chunk_index is not None:
                sel &= cidx < int(max_chunk_index)

            w_val = np.asarray(cands["reco_W"][sel], dtype=float)
            m_val = np.asarray(cands["reco_mass"][sel], dtype=float)
            fw = np.asarray(cands["foam_weight"][sel], dtype=float)
            fw2 = np.asarray(cands.get("foam_weight_sq", cands["foam_weight"] ** 2)[sel], dtype=float)

            counts_2d, _, _ = np.histogram2d(w_val, m_val, bins=(w_edges, MASS_EDGES_50))
            sumw_2d, _, _ = np.histogram2d(w_val, m_val, bins=(w_edges, MASS_EDGES_50), weights=fw)
            sumw2_2d, _, _ = np.histogram2d(w_val, m_val, bins=(w_edges, MASS_EDGES_50), weights=fw2)

            in_1s = np.abs(m_val - mass_center_1s) <= mass_halfwidth_1s
            sumw_1s, _ = np.histogram(w_val[in_1s], bins=w_edges, weights=fw[in_1s])
            sumw2_1s, _ = np.histogram(w_val[in_1s], bins=w_edges, weights=fw2[in_1s])

            scale = 0.5 * float(luminosity_invfb) * 1000.0 * float(rates_e[h]["cross_section_pb"])
            f_2d = sumw_2d / G_p
            v_2d = ((1.0 - f_2d) ** 2 * sumw2_2d + (f_2d ** 2) * np.maximum(0.0, Vg_p - sumw2_2d)) / (
                G_p ** 2
            )
            f_1s = sumw_1s / G_p
            v_1s = ((1.0 - f_1s) ** 2 * sumw2_1s + (f_1s ** 2) * np.maximum(0.0, Vg_p - sumw2_1s)) / (
                G_p ** 2
            )

            exp_grid += scale * f_2d
            var_grid += (scale ** 2) * v_2d
            exp_win += scale * f_1s
            var_win += (scale ** 2) * v_1s
            raw_grid_by_h[h] = counts_2d.astype(int).tolist()
            denom_by_h[h] = {
                "n_chunks": len(p_ids),
                "n_generated": ngen_p,
                "generated_sumw": G_p,
                "generated_sumw2": Vg_p,
                "selected_candidates": int(sel.sum()),
            }

        halves_out[pname] = {
            "parity": parity,
            "expected": exp_grid,
            "mc_variance": var_grid,
            "in_1s_window_expected": exp_win,
            "in_1s_window_mc_sd": np.sqrt(np.maximum(0.0, var_win)),
            "raw_counts_by_helicity": raw_grid_by_h,
            "denominators": denom_by_h,
        }

    for h in ("hminus", "hplus"):
        if not chunk_sets[h][0].isdisjoint(chunk_sets[h][1]):
            raise ValueError(f"Overlapping BH chunks in {setting} {h}")

    return halves_out


def build_filtered_signal_and_response(
    signal_norm_roots: dict[str, Path],
    base_cfg: dict[str, Any],
    setting: str,
    w_edges: np.ndarray,
    luminosity_invfb: float,
    reco_mass_window_sigma: float,
) -> tuple[dict[str, Any], dict[str, Any], dict[str, Any]]:
    """Build disjoint train/heldout filtered signal (W_reco, m_ee) histograms and 1S W response.

    Returns ``(signal_forward, response_forward, swapped_pair)`` where ``swapped_pair``
    exchanges the ``train`` and ``heldout`` halves for full sample-swap closure.
    """
    _require_tagged_proton_selection_env()
    cfg = json.loads(json.dumps(base_cfg))
    cfg["target_lumi_invfb"] = float(luminosity_invfb)
    cfg["reco_mass_window_sigma"] = float(reco_mass_window_sigma)
    w_edges = np.asarray(w_edges, dtype=float)
    fraction = float(cfg.get("train_fraction", 0.5))
    seed_base = int(cfg.get("seed", 20260402))

    states_fwd: dict[str, Any] = {}
    states_rev: dict[str, Any] = {}

    for state in STATES:
        rp = signal_norm_roots[state]
        with uproot.open(rp) as f:
            norm_meta = json.loads(str(f["framework_normalization"]))
            n_gen = int(round(float(norm_meta["generated_events_h_EventCount"])))
            tree = f["UpsilonTree"]
            raw_arrays = tree.arrays(BRANCHES, library="np")
            arrays = {name: np.asarray(raw_arrays[name], dtype=float) for name in BRANCHES}

        # Handle both unfiltered tuples (num_entries == n_gen) and pre-filtered tuples (num_entries <= n_gen)
        n_rows = len(arrays["reco_W"])
        spec = cfg["states"][state]
        truth, broad = selection_masks(
            arrays,
            state,
            cfg["electron_energy"],
            spec["q2_max"],
            *cfg["w_range"],
            cfg["truth_mass_window"],
        )
        valid_pt = np.isfinite(arrays["reco_pT"]) & (arrays["reco_pT"] >= 0.0)
        fid = daughter_fiducial_mask(
            arrays["reco_ePlus_pT"],
            arrays["reco_ePlus_eta"],
            arrays["reco_decay_eMinus_pT"],
            arrays["reco_decay_eMinus_eta"],
        )
        broad = broad & valid_pt & fid

        bins = selection_bins(
            arrays["reco_mass"],
            arrays["reco_W"],
            arrays["sigma_epz"],
            proton_tag_mask(arrays),
            setting,
            "proton-tagged",
        )
        candidates = (bins >= 0) & valid_pt & fid
        if not np.array_equal(truth & candidates, broad):
            raise ValueError(f"Signal vs BH selection mismatch inside truth fiducial for {state}")

        rate = float(spec["visible_xsec_fb"]) * float(luminosity_invfb) / float(n_gen)
        split_seed = seed_base + list(STATE_DEFAULTS).index(state) * 1000003
        train_mask = np.random.default_rng(split_seed).random(n_rows) < fraction

        def _win_mask(s_key: str) -> np.ndarray:
            p_s = cfg["states"][s_key]
            return np.abs(arrays["reco_mass"] - float(p_s["mass"])) <= (
                float(reco_mass_window_sigma) * float(p_s["sigma"])
            )

        own_win = _win_mask(state)
        one_s_win = _win_mask("1S")
        in_w_true = (arrays["true_W"] >= w_edges[0]) & (arrays["true_W"] <= w_edges[-1])

        parts: dict[str, Any] = {}
        resp_parts: dict[str, Any] = {}
        for part_key, sub_mask, prob in (
            ("train", train_mask, fraction),
            ("heldout", ~train_mask, 1.0 - fraction),
        ):
            w_ev = rate / prob
            sel_b = sub_mask & broad
            c_2d = np.histogram2d(
                arrays["reco_W"][sel_b], arrays["reco_mass"][sel_b], bins=(w_edges, MASS_EDGES_50)
            )[0]
            sel_n = sel_b & own_win
            own_1d = np.histogram(arrays["reco_W"][sel_n], bins=w_edges)[0]
            ones_1d = np.histogram(arrays["reco_W"][sel_b & one_s_win], bins=w_edges)[0]
            parts[part_key] = {
                "mass_expected": (c_2d * w_ev).tolist(),
                "window_expected": (own_1d * w_ev).tolist(),
                "in_1s_window_expected": (ones_1d * w_ev).tolist(),
            }
            if state == "1S":
                t_raw = np.histogram(arrays["true_W"][sub_mask & truth], bins=w_edges)[0]
                m_raw = np.histogram2d(
                    arrays["reco_W"][sel_n], arrays["true_W"][sel_n], bins=(w_edges, w_edges)
                )[0]
                f_raw = np.histogram(arrays["reco_W"][sel_n & (~in_w_true)], bins=w_edges)[0]
                resp_parts[part_key] = {
                    "truth_raw": t_raw.astype(int),
                    "matched_raw": m_raw.astype(int),
                    "feed_in_raw": f_raw.astype(int),
                    "reco_narrow_raw": own_1d.astype(int),
                    "weight": w_ev,
                }

        states_fwd[state] = {
            "n_generated": n_gen,
            "n_selected_fiducial": int(broad.sum()),
            "event_weight": rate,
            "train": parts["train"],
            "heldout": parts["heldout"],
            "resp_parts": resp_parts,
        }
        states_rev[state] = {
            "n_generated": n_gen,
            "n_selected_fiducial": int(broad.sum()),
            "event_weight": rate,
            "train": parts["heldout"],
            "heldout": parts["train"],
            "resp_parts": {"train": resp_parts.get("heldout"), "heldout": resp_parts.get("train")}
            if state == "1S"
            else {},
        }

    def _assemble_sig_and_resp(st_map: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
        sig_obj = {
            "setting": setting,
            "selection": "proton-tagged",
            "luminosity_fb_inv": float(luminosity_invfb),
            "w_edges_GeV": w_edges.tolist(),
            "mass_edges_GeV": MASS_EDGES_50.tolist(),
            "states": st_map,
        }
        rp1 = st_map["1S"]["resp_parts"]
        tr = rp1["train"]
        ho = rp1["heldout"]
        resp_mat = tr["matched_raw"] / np.maximum(tr["truth_raw"], 1)
        train_broad = np.asarray(st_map["1S"]["train"]["mass_expected"], dtype=float).sum(axis=1)
        train_narrow = tr["reco_narrow_raw"] * tr["weight"]
        win_frac = train_narrow / np.maximum(train_broad, 1e-12)
        sc_1s = cfg["states"]["1S"]
        scale_info = observable_cross_section_scaling(cfg, sc_1s, "w", w_edges)
        hw = float(reco_mass_window_sigma) * float(sc_1s["sigma"])
        resp_obj = {
            "w_edges_GeV": w_edges.tolist(),
            "luminosity_fb_inv": float(luminosity_invfb),
            "mass_center_GeV": float(sc_1s["mass"]),
            "mass_halfwidth_GeV": hw,
            "mass_window_GeV": [float(sc_1s["mass"] - hw), float(sc_1s["mass"] + hw)],
            "response_reco_by_truth": resp_mat.tolist(),
            "efficiency_by_truth": resp_mat.sum(axis=0).tolist(),
            "feed_in_expected": (tr["feed_in_raw"] * tr["weight"]).tolist(),
            "pb_per_truth_event": [float(x) for x in scale_info["factors"]],
            "integrated_photon_flux": [float(x) for x in scale_info["bin_flux"]],
            "train_window_fraction": win_frac.tolist(),
            "train_truth_expected": (tr["truth_raw"] * tr["weight"]).tolist(),
            "heldout_truth_expected": (ho["truth_raw"] * ho["weight"]).tolist(),
            "heldout_truth_pb": (
                ho["truth_raw"] * ho["weight"] * np.asarray(scale_info["factors"], dtype=float)
            ).tolist(),
        }
        return sig_obj, resp_obj

    sig_f, resp_f = _assemble_sig_and_resp(states_fwd)
    sig_r, resp_r = _assemble_sig_and_resp(states_rev)
    return sig_f, resp_f, {"signal": sig_r, "response": resp_r}


def _build_joint_pdfs(
    signal: dict[str, Any],
    bh_cal: np.ndarray,
    bandwidth_GeV: float = DEFAULT_BANDWIDTH_GEV,
) -> np.ndarray:
    """Build (n_W, n_mass, 4) normalized PDFs for (1S, 2S, 3S, smoothed BH) from training split."""
    mass_edges = np.asarray(signal["mass_edges_GeV"], dtype=float)
    bh_sm = smooth_background(bh_cal, mass_edges, bandwidth_GeV)
    # Guard against empty bins in extreme tails by tiny floor before normalizing
    train_list = []
    for s in STATES:
        arr = np.asarray(signal["states"][s]["train"]["mass_expected"], dtype=float)
        # If any W row has zero signal support in a state, fall back to W-integrated training shape
        row_sums = arr.sum(axis=1, keepdims=True)
        fallback = np.maximum(arr.sum(axis=0, keepdims=True), 1e-12)
        arr_safe = np.where(row_sums > 0, arr, fallback)
        train_list.append(np.maximum(arr_safe, 1e-14))
    bh_row_sums = bh_sm.sum(axis=1, keepdims=True)
    bh_fallback = np.maximum(bh_sm.sum(axis=0, keepdims=True), 1e-12)
    bh_safe = np.maximum(np.where(bh_row_sums > 0, bh_sm, bh_fallback), 1e-14)
    tpl = np.stack([*train_list, bh_safe], axis=-1)
    return tpl / tpl.sum(axis=1, keepdims=True)


def _fit_joint_w_spectrum(
    pseudo_2d: np.ndarray,
    design: np.ndarray,
    offset: np.ndarray,
    start: np.ndarray,
    n_true: int,
    with_intervals: bool = True,
) -> tuple[dict[str, Any], np.ndarray]:
    flat = np.asarray(pseudo_2d, dtype=float).ravel()
    fit, dev = fit_mixture(flat, design, start, offset)
    intervals = None
    if with_intervals:
        intervals = [
            list(profile_interval(flat, design, idx, fit, offset, threshold=1.0))
            for idx in range(n_true)
        ]
    return {
        "unfolded_1S_pb": fit[:n_true].tolist(),
        "intervals_68pct_pb": intervals,
        "local_2S_3S_BH_yields": fit[n_true:].reshape(-1, 3).tolist(),
        "poisson_deviance": float(dev),
    }, fit


def _fit_per_w_bin_parametric_and_unfold(
    pseudo_2d: np.ndarray,
    signal_cal: dict[str, Any],
    response: dict[str, Any],
    with_intervals: bool = True,
) -> dict[str, Any]:
    """Two-step extraction: per-W-bin 3-state + sideband exp_linear mass fit -> covariance unfold."""
    edges_m = np.asarray(signal_cal["mass_edges_GeV"], dtype=float)
    n_w, n_m = pseudo_2d.shape
    center_m = 0.5 * (edges_m[0] + edges_m[-1])
    halfspan_m = 0.5 * (edges_m[-1] - edges_m[0])
    m_centers = 0.5 * (edges_m[:-1] + edges_m[1:])
    u_centers = (m_centers - center_m) / halfspan_m

    # Normalized signal line shapes per W bin from training split (no BH MC shape assumed!)
    sig_pdfs = np.zeros((n_w, n_m, 3), dtype=float)
    for j, s in enumerate(STATES):
        arr = np.asarray(signal_cal["states"][s]["train"]["mass_expected"], dtype=float)
        rsum = arr.sum(axis=1, keepdims=True)
        fb = np.maximum(arr.sum(axis=0, keepdims=True), 1e-12)
        safe = np.maximum(np.where(rsum > 0, arr, fb), 1e-14)
        sig_pdfs[:, :, j] = safe / safe.sum(axis=1, keepdims=True)

    y_1s = np.zeros(n_w, dtype=float)
    var_1s = np.zeros(n_w, dtype=float)
    local_params = []

    # Sideband mask for initializing slope & BH yield
    sb_mask = (m_centers < 9.15) | ((m_centers > 9.72) & (m_centers < 9.84)) | (m_centers > 10.65)

    for r in range(n_w):
        counts_r = np.asarray(pseudo_2d[r], dtype=float)
        tot_r = max(float(counts_r.sum()), 1.0)
        p_sig_r = sig_pdfs[r]  # (n_m, 3)

        sb_sum = float(counts_r[sb_mask].sum())
        sb_frac_approx = float(sb_mask.mean())
        b_init = min(tot_r * 0.85, max(sb_sum / max(sb_frac_approx, 0.2), 1.0))
        s1_init = max(tot_r - b_init, 0.5) * 0.75
        x0 = np.array([s1_init, 0.12 * s1_init, 0.08 * s1_init, b_init, -0.5], dtype=float)
        lo_b = np.array([0.0, 0.0, 0.0, 0.0, -6.0], dtype=float)
        hi_b = np.array([10.0 * tot_r + 200.0] * 4 + [6.0], dtype=float)
        x0 = np.clip(x0, lo_b, hi_b)
        pos = counts_r > 0

        def _nll_and_grad(x: np.ndarray) -> tuple[float, np.ndarray]:
            n1, n2, n3, nb, sl = float(x[0]), float(x[1]), float(x[2]), float(x[3]), float(x[4])
            p_b = continuum_probabilities(edges_m, "exp_linear", np.array([sl]))
            # Derivative dp_b / d(sl) = p_b * (u - <u >_{p_b})
            u_mean = float(np.dot(p_b, u_centers))
            dp_b = p_b * (u_centers - u_mean)
            mu = n1 * p_sig_r[:, 0] + n2 * p_sig_r[:, 1] + n3 * p_sig_r[:, 2] + nb * p_b
            mu_safe = np.maximum(mu, 1e-30)
            # Extended Poisson NLL (up to data-only constant)
            nll = float(np.sum(mu) - np.dot(counts_r[pos], np.log(mu_safe[pos])))
            jac_cols = np.column_stack([p_sig_r[:, 0], p_sig_r[:, 1], p_sig_r[:, 2], p_b, nb * dp_b])
            weight_score = np.ones(n_m, dtype=float)
            weight_score[pos] -= counts_r[pos] / mu_safe[pos]
            grad = jac_cols.T @ weight_score
            return nll, grad

        res = minimize(
            _nll_and_grad,
            x0,
            method="L-BFGS-B",
            jac=True,
            bounds=list(zip(lo_b, hi_b)),
            options={"ftol": 1e-12, "gtol": 1e-7, "maxiter": 500},
        )
        xr = res.x
        n1, n2, n3, nb, sl = [float(v) for v in xr]
        p_b = continuum_probabilities(edges_m, "exp_linear", np.array([sl]))
        u_mean = float(np.dot(p_b, u_centers))
        dp_b = p_b * (u_centers - u_mean)
        mu = np.maximum(n1 * p_sig_r[:, 0] + n2 * p_sig_r[:, 1] + n3 * p_sig_r[:, 2] + nb * p_b, 1e-9)

        # Fisher information I_r = J^T diag(1/mu) J for active parameters (plus >=1 count floor if N_1S->0)
        J = np.column_stack([p_sig_r[:, 0], p_sig_r[:, 1], p_sig_r[:, 2], p_b, nb * dp_b])
        # Keep parameter 0 (N_1S) and parameter 3 (N_BH) always active; include 2S, 3S, slope when interior
        active_cols = [0]
        for c_idx in (1, 2):
            if xr[c_idx] > 1e-4:
                active_cols.append(c_idx)
        active_cols.append(3)
        if nb > 1e-3 and (-5.95 < sl < 5.95):
            active_cols.append(4)
        J_act = J[:, active_cols]
        fisher = (J_act.T * (1.0 / mu)) @ J_act
        # Tiny ridge for numerical invertibility in low-count bins
        cov_act = np.linalg.inv(fisher + 1e-9 * np.eye(len(active_cols)))
        v1 = max(float(cov_act[0, 0]), 1.0)
        y_1s[r] = n1
        var_1s[r] = v1
        local_params.append(
            {
                "yield_1S": n1,
                "yield_1S_sd": math.sqrt(v1),
                "yield_2S": n2,
                "yield_3S": n3,
                "yield_BH": nb,
                "exp_slope": sl,
            }
        )

    # Propagate signal-yield covariance Sigma_1S = diag(var_1s) into nonnegative response unfolding:
    # E[N_1S_broad, r] = feed_broad_r + sum_t (R_{r,t} / (pb_t * frac_r)) * sigma_t
    R = np.asarray(response["response_reco_by_truth"], dtype=float)
    pb_fac = np.asarray(response["pb_per_truth_event"], dtype=float)
    frac_win = np.asarray(response["train_window_fraction"], dtype=float)
    feed_narrow = np.asarray(response["feed_in_expected"], dtype=float)
    feed_broad = feed_narrow / np.maximum(frac_win, 1e-12)
    M = R / (pb_fac[None, :] * np.maximum(frac_win[:, None], 1e-12))

    inv_sd = 1.0 / np.sqrt(var_1s)
    M_w = M * inv_sd[:, None]
    rhs_w = (y_1s - feed_broad) * inv_sd
    n_true = M.shape[1]

    sig_init = np.maximum(np.asarray(response["heldout_truth_pb"], dtype=float), 1.0)
    upper_sig = np.full(n_true, max(float(sig_init.max()) * 20.0, 5000.0))

    res_unf = least_squares(
        lambda s_vec: M_w @ s_vec - rhs_w,
        sig_init,
        bounds=(np.zeros(n_true), upper_sig),
        ftol=1e-12,
        xtol=1e-12,
        gtol=1e-12,
    )
    sig_hat = res_unf.x
    chi2_min = float(np.sum((M_w @ sig_hat - rhs_w) ** 2))

    intervals = None
    cov_sigma = None
    # Linearized propagated covariance (M^T Sigma_1S^{-1} M)^{-1}
    info_sig = M_w.T @ M_w
    if np.linalg.cond(info_sig) < 1e10:
        cov_sigma = np.linalg.inv(info_sig).tolist()

    if with_intervals:
        intervals = []
        for idx in range(n_true):
            keep = [k for k in range(n_true) if k != idx]

            def _prof_chi2(val: float) -> float:
                if val < 0:
                    return float("inf")
                if not keep:
                    return float(np.sum((M_w[:, [idx]] * val - rhs_w[:, None]) ** 2))
                r_sub = rhs_w - M_w[:, idx] * val
                sub_res = least_squares(
                    lambda s_sub: M_w[:, keep] @ s_sub - r_sub,
                    np.maximum(sig_hat[keep], 1e-3),
                    bounds=(np.zeros(len(keep)), upper_sig[keep]),
                    ftol=1e-10,
                    xtol=1e-10,
                    gtol=1e-10,
                )
                return float(np.sum((M_w[:, keep] @ sub_res.x - r_sub) ** 2))

            c0 = float(sig_hat[idx])
            lo_v = (
                float(brentq(lambda v: _prof_chi2(v) - chi2_min - 1.0, 0.0, c0, xtol=1e-3))
                if (c0 > 1e-6 and (_prof_chi2(0.0) - chi2_min) > 1.0)
                else 0.0
            )
            step = max(5.0, 0.25 * max(c0, 10.0))
            hi_v = None
            for _ in range(40):
                trial = min(c0 + step, float(upper_sig[idx]))
                if _prof_chi2(trial) - chi2_min >= 1.0:
                    hi_v = float(
                        brentq(lambda v: _prof_chi2(v) - chi2_min - 1.0, c0, trial, xtol=1e-3)
                    )
                    break
                if trial >= float(upper_sig[idx]):
                    break
                step *= 2.0
            intervals.append([lo_v, hi_v])

    return {
        "unfolded_1S_pb": sig_hat.tolist(),
        "intervals_68pct_pb": intervals,
        "chi2_min": chi2_min,
        "extracted_1S_broad_yields": y_1s.tolist(),
        "extracted_1S_broad_variances": var_1s.tolist(),
        "propagated_cross_section_covariance_pb2": cov_sigma,
        "per_w_bin_mass_fits": local_params,
    }


def _pauli_detector_2d_multiplier(
    energy: str,
    w_edges: np.ndarray,
    mass_edges: np.ndarray,
) -> np.ndarray | None:
    """Project the saved detector-selected 2D (W_reco, m_reco) Pauli/EpIC ratio onto (w_edges, mass_edges)."""
    if not QED_VALIDATION_PATH.is_file():
        return None
    qed = json.loads(QED_VALIDATION_PATH.read_text())
    det = (
        qed.get("identical_electron_pauli_checks_fiducial", {})
        .get("detector_selected_pauli_vs_w_and_mass", {})
    )
    if energy == "9x275":
        rkey = (
            "9x275_q2_lt_10_4bin"
            if len(w_edges) == 5 and np.allclose(w_edges, [20.0, 45.0, 55.0, 70.0, 100.0])
            else "9x275_q2_lt_10_5bin"
        )
    else:
        rkey = "9x130_q2_lt_10_3bin"
    reg = det.get(rkey)
    if not reg or "proton_tagged" not in reg:
        return None
    src_we = np.asarray(reg["w_edges_GeV"], dtype=float)
    src_me = np.asarray(reg["mass_edges_0p5GeV"], dtype=float)
    r2d = np.asarray(reg["proton_tagged"]["ratio_2d_w_by_mass_0p5GeV"], dtype=float)

    m_centers = 0.5 * (mass_edges[:-1] + mass_edges[1:])
    mi = np.clip(np.searchsorted(src_me, m_centers, side="right") - 1, 0, len(src_me) - 2)
    n_w = len(w_edges) - 1
    out = np.ones((n_w, len(m_centers)), dtype=float)
    for wb in range(n_w):
        lo_w, hi_w = float(w_edges[wb]), float(w_edges[wb + 1])
        overlaps = np.maximum(0.0, np.minimum(hi_w, src_we[1:]) - np.maximum(lo_w, src_we[:-1]))
        if overlaps.sum() > 0:
            w_weights = overlaps / overlaps.sum()
            row_r = np.sum(r2d * w_weights[:, None], axis=0)
            out[wb, :] = row_r[mi]
    return out


def _distorted_bh_grids(
    bh_grid: np.ndarray,
    mass_edges: np.ndarray,
    *,
    energy: str = "9x275",
    w_edges: np.ndarray | None = None,
) -> dict[str, np.ndarray]:
    """Construct independently distorted continuum shapes in mass and W, including detector-selected Pauli."""
    m_centers = 0.5 * (mass_edges[:-1] + mass_edges[1:])
    center = 0.5 * (mass_edges[0] + mass_edges[-1])
    halfspan = 0.5 * (mass_edges[-1] - mass_edges[0])
    u = (m_centers - center) / halfspan
    row_totals = np.maximum(bh_grid.sum(axis=1, keepdims=True), 1e-15)

    def _reweight_mass(factor_1d: np.ndarray) -> np.ndarray:
        raw = bh_grid * factor_1d[None, :]
        # Preserve each W bin's total BH yield to isolate pure mass-shape distortion
        return raw * (row_totals / np.maximum(raw.sum(axis=1, keepdims=True), 1e-15))

    n_w = bh_grid.shape[0]
    w_tilt = np.linspace(0.85, 1.15, n_w)[:, None]
    out = {
        "mass_slope_plus_0p25": _reweight_mass(np.exp(+0.25 * u)),
        "mass_slope_minus_0p25": _reweight_mass(np.exp(-0.25 * u)),
        "mass_curv_plus_0p20": _reweight_mass(np.exp(+0.20 * (u * u - 1.0 / 3.0))),
        "mass_curv_minus_0p20": _reweight_mass(np.exp(-0.20 * (u * u - 1.0 / 3.0))),
        "w_dependent_bh_norm_0p85_to_1p15": bh_grid * w_tilt,
    }
    if w_edges is not None:
        p_mult = _pauli_detector_2d_multiplier(energy, np.asarray(w_edges, dtype=float), mass_edges)
        if p_mult is not None and p_mult.shape == bh_grid.shape:
            out["pauli_detector_2d_w_mass"] = bh_grid * p_mult
    return out


def _run_toy_ensemble_direction(
    *,
    gen_mean_2d: np.ndarray,
    design_cal: np.ndarray,
    offset_cal: np.ndarray,
    start_cal: np.ndarray,
    sig_cal: dict[str, Any],
    resp_cal: dict[str, Any],
    truth_pb: np.ndarray,
    n_toys: int,
    seed: int,
) -> tuple[list[np.ndarray], np.ndarray, int, list[np.ndarray], np.ndarray, int]:
    """Run ``n_toys`` Poisson pseudo-experiments for both joint and two-step W extractors."""
    n_true = len(truth_pb)
    rng = np.random.default_rng(seed)
    _, fit_gen_center = _fit_joint_w_spectrum(
        gen_mean_2d, design_cal, offset_cal, start_cal, n_true, with_intervals=False
    )

    joint_draws: list[np.ndarray] = []
    joint_cov_truth = np.zeros(n_true, dtype=int)
    joint_failures = 0

    twostep_draws: list[np.ndarray] = []
    twostep_cov_truth = np.zeros(n_true, dtype=int)
    twostep_failures = 0

    R_mat = np.asarray(resp_cal["response_reco_by_truth"], dtype=float)
    pb_fac = np.asarray(resp_cal["pb_per_truth_event"], dtype=float)
    frac_win = np.asarray(resp_cal["train_window_fraction"], dtype=float)
    feed_broad = np.asarray(resp_cal["feed_in_expected"], dtype=float) / np.maximum(frac_win, 1e-12)
    M_mat = R_mat / (pb_fac[None, :] * np.maximum(frac_win[:, None], 1e-12))

    for _ in range(n_toys):
        counts_2d = rng.poisson(gen_mean_2d).astype(float)
        flat_c = counts_2d.ravel()

        try:
            f_vec, d_min = fit_mixture(flat_c, design_cal, fit_gen_center, offset_cal)
            ok_prof = True
            cov_flags = np.zeros(n_true, dtype=bool)
            for idx in range(n_true):
                d_tr = profile_deviance(
                    flat_c, design_cal, idx, float(truth_pb[idx]), f_vec, offset_cal
                )
                if not np.isfinite(d_tr) or (d_tr - d_min) < -1e-3:
                    ok_prof = False
                    break
                cov_flags[idx] = max(0.0, d_tr - d_min) <= 1.0
            if ok_prof:
                joint_draws.append(f_vec[:n_true].copy())
                joint_cov_truth += cov_flags.astype(int)
            else:
                joint_failures += 1
        except RuntimeError:
            joint_failures += 1

        try:
            ts_toy = _fit_per_w_bin_parametric_and_unfold(
                counts_2d, sig_cal, resp_cal, with_intervals=False
            )
            s_hat = np.asarray(ts_toy["unfolded_1S_pb"], dtype=float)
            v_1s = np.asarray(ts_toy["extracted_1S_broad_variances"], dtype=float)
            y_1s = np.asarray(ts_toy["extracted_1S_broad_yields"], dtype=float)
            inv_sd = 1.0 / np.sqrt(v_1s)
            M_w = M_mat * inv_sd[:, None]
            rhs_w = (y_1s - feed_broad) * inv_sd
            c_min = float(ts_toy["chi2_min"])
            upper_s = np.full(n_true, max(float(truth_pb.max()) * 20.0, 5000.0))

            cov_ts = np.zeros(n_true, dtype=bool)
            for idx in range(n_true):
                keep = [k for k in range(n_true) if k != idx]
                r_sub = rhs_w - M_w[:, idx] * float(truth_pb[idx])
                if keep:
                    sub_r = least_squares(
                        lambda s_sub: M_w[:, keep] @ s_sub - r_sub,
                        np.maximum(s_hat[keep], 1e-3),
                        bounds=(np.zeros(len(keep)), upper_s[keep]),
                        ftol=1e-9,
                        xtol=1e-9,
                        gtol=1e-9,
                    )
                    c_tr = float(np.sum((M_w[:, keep] @ sub_r.x - r_sub) ** 2))
                else:
                    c_tr = float(np.sum(r_sub ** 2))
                cov_ts[idx] = max(0.0, c_tr - c_min) <= 1.0
            twostep_draws.append(s_hat)
            twostep_cov_truth += cov_ts.astype(int)
        except Exception:
            twostep_failures += 1

    return (
        joint_draws,
        joint_cov_truth,
        joint_failures,
        twostep_draws,
        twostep_cov_truth,
        twostep_failures,
    )


def _run_one_w_grid_study(
    *,
    label: str,
    energy: str,
    setting: str,
    base_cfg: dict[str, Any],
    w_edges: list[float],
    luminosity_invfb: float,
    reco_mass_window_sigma: float,
    template_paths: dict[str, Path],
    candidate_npz_paths: dict[str, Path],
    signal_norm_roots: dict[str, Path],
    rates_e: dict[str, Any],
    n_toys: int,
    seed: int,
    max_chunk_index: int | None = None,
    run_reverse_toys: bool = True,
) -> dict[str, Any]:
    w_arr = np.asarray(w_edges, dtype=float)
    n_true = len(w_arr) - 1

    sig_fwd, resp_fwd, swapped = build_filtered_signal_and_response(
        signal_norm_roots,
        base_cfg,
        setting,
        w_arr,
        luminosity_invfb,
        reco_mass_window_sigma,
    )
    bh_halves = build_disjoint_bh_w_mass_halves(
        template_paths,
        candidate_npz_paths,
        rates_e,
        setting,
        w_arr,
        luminosity_invfb,
        resp_fwd["mass_center_GeV"],
        resp_fwd["mass_halfwidth_GeV"],
        max_chunk_index=max_chunk_index,
    )

    bh_A = bh_halves["even_A"]["expected"]
    bh_B = bh_halves["odd_B"]["expected"]
    heldout_sig = sum(
        np.asarray(sig_fwd["states"][s]["heldout"]["mass_expected"], dtype=float) for s in STATES
    )
    train_sig = sum(
        np.asarray(sig_fwd["states"][s]["train"]["mass_expected"], dtype=float) for s in STATES
    )
    truth_fwd_pb = np.asarray(resp_fwd["heldout_truth_pb"], dtype=float)
    truth_rev_pb = np.asarray(swapped["response"]["heldout_truth_pb"], dtype=float)

    # 1. Joint (W_reco, m_ee) sideband-constrained response fits
    pdfs_A = _build_joint_pdfs(sig_fwd, bh_A, DEFAULT_BANDWIDTH_GEV)
    design_A, offset_A = fold_mass_shapes(pdfs_A, resp_fwd)
    inj_broad_B = np.stack(
        [
            np.asarray(sig_fwd["states"]["2S"]["heldout"]["mass_expected"], dtype=float).sum(axis=1),
            np.asarray(sig_fwd["states"]["3S"]["heldout"]["mass_expected"], dtype=float).sum(axis=1),
            bh_B.sum(axis=1),
        ],
        axis=-1,
    )
    start_A = np.r_[np.maximum(truth_fwd_pb, 1.0), np.maximum(inj_broad_B.ravel(), 0.5)]

    bh_A_sm = smooth_background(bh_A, MASS_EDGES_50, DEFAULT_BANDWIDTH_GEV)
    bh_B_sm = smooth_background(bh_B, MASS_EDGES_50, DEFAULT_BANDWIDTH_GEV)

    joint_matched, _ = _fit_joint_w_spectrum(
        heldout_sig + bh_A_sm, design_A, offset_A, start_A, n_true
    )
    joint_A_to_B, _ = _fit_joint_w_spectrum(
        heldout_sig + bh_B, design_A, offset_A, start_A, n_true
    )
    joint_A_to_B_sm, _ = _fit_joint_w_spectrum(
        heldout_sig + bh_B_sm, design_A, offset_A, start_A, n_true
    )

    # Full sample swap: calibrate on (heldout signal, odd_B BH) -> fit (train signal, raw/smoothed even_A BH)
    pdfs_B_swap = _build_joint_pdfs(swapped["signal"], bh_B, DEFAULT_BANDWIDTH_GEV)
    design_B_swap, offset_B_swap = fold_mass_shapes(pdfs_B_swap, swapped["response"])
    inj_broad_A = np.stack(
        [
            np.asarray(swapped["signal"]["states"]["2S"]["heldout"]["mass_expected"], dtype=float).sum(axis=1),
            np.asarray(swapped["signal"]["states"]["3S"]["heldout"]["mass_expected"], dtype=float).sum(axis=1),
            bh_A.sum(axis=1),
        ],
        axis=-1,
    )
    start_B_swap = np.r_[np.maximum(truth_rev_pb, 1.0), np.maximum(inj_broad_A.ravel(), 0.5)]
    joint_B_to_A_swapped, _ = _fit_joint_w_spectrum(
        train_sig + bh_A, design_B_swap, offset_B_swap, start_B_swap, n_true
    )

    # Bandwidth sensitivity on disjoint B
    joint_bandwidths = {}
    for bw in (0.05, 0.15):
        pdfs_bw = _build_joint_pdfs(sig_fwd, bh_A, bw)
        d_bw, o_bw = fold_mass_shapes(pdfs_bw, resp_fwd)
        joint_bandwidths[f"{bw:.2f}_GeV"] = _fit_joint_w_spectrum(
            heldout_sig + bh_B, d_bw, o_bw, start_A, n_true, with_intervals=False
        )[0]

    # Independently distorted BH continuum shapes (including detector-selected 2D Pauli W x mass)
    distorted_inputs = _distorted_bh_grids(
        bh_B_sm, MASS_EDGES_50, energy=energy, w_edges=w_arr
    )
    joint_distorted = {}
    twostep_distorted = {}
    for dname, dgrid in distorted_inputs.items():
        j_res, _ = _fit_joint_w_spectrum(
            heldout_sig + dgrid, design_A, offset_A, start_A, n_true, with_intervals=False
        )
        j_res["shift_vs_truth_pb"] = (
            np.asarray(j_res["unfolded_1S_pb"], dtype=float) - truth_fwd_pb
        ).tolist()
        joint_distorted[dname] = j_res

        ts_d = _fit_per_w_bin_parametric_and_unfold(
            heldout_sig + dgrid, sig_fwd, resp_fwd, with_intervals=False
        )
        ts_d["shift_vs_truth_pb"] = (
            np.asarray(ts_d["unfolded_1S_pb"], dtype=float) - truth_fwd_pb
        ).tolist()
        twostep_distorted[dname] = {
            "unfolded_1S_pb": ts_d["unfolded_1S_pb"],
            "shift_vs_truth_pb": ts_d["shift_vs_truth_pb"],
            "chi2_min": ts_d["chi2_min"],
        }

    # 2. Two-step per-W-bin 3-state + parametric sideband mass fit -> yield covariance unfolding
    twostep_A_to_B = _fit_per_w_bin_parametric_and_unfold(
        heldout_sig + bh_B, sig_fwd, resp_fwd, with_intervals=True
    )
    twostep_B_to_A_swapped = _fit_per_w_bin_parametric_and_unfold(
        train_sig + bh_A, swapped["signal"], swapped["response"], with_intervals=True
    )

    # 3. Forward (train A -> generate smoothed B) and Reverse (train B -> generate smoothed A) toys
    (
        joint_draws,
        joint_cov_truth,
        joint_failures,
        twostep_draws,
        twostep_cov_truth,
        twostep_failures,
    ) = _run_toy_ensemble_direction(
        gen_mean_2d=heldout_sig + bh_B_sm,
        design_cal=design_A,
        offset_cal=offset_A,
        start_cal=start_A,
        sig_cal=sig_fwd,
        resp_cal=resp_fwd,
        truth_pb=truth_fwd_pb,
        n_toys=n_toys,
        seed=seed,
    )

    rev_joint_summary = None
    rev_twostep_summary = None
    if run_reverse_toys and n_toys > 0:
        (
            rj_draws,
            rj_cov,
            rj_fail,
            rt_draws,
            rt_cov,
            rt_fail,
        ) = _run_toy_ensemble_direction(
            gen_mean_2d=train_sig + bh_A_sm,
            design_cal=design_B_swap,
            offset_cal=offset_B_swap,
            start_cal=start_B_swap,
            sig_cal=swapped["signal"],
            resp_cal=swapped["response"],
            truth_pb=truth_rev_pb,
            n_toys=n_toys,
            seed=seed + 50000,
        )
        for tag_m, dr_l, cv_c, fl_c in (
            ("joint", rj_draws, rj_cov, rj_fail),
            ("twostep", rt_draws, rt_cov, rt_fail),
        ):
            nok_r = len(dr_l)
            arr_r = np.asarray(dr_l, dtype=float) if nok_r else np.zeros((0, n_true))
            m_r = arr_r.mean(axis=0) if nok_r else np.full(n_true, np.nan)
            sd_r = arr_r.std(axis=0, ddof=1) if nok_r > 1 else np.ones(n_true)
            cov_r = cv_c / max(nok_r, 1)
            cov_se_r = np.sqrt(cov_r * (1.0 - cov_r) / max(nok_r, 1))
            zf_r = np.mean(arr_r <= 1e-6, axis=0) if nok_r else np.ones(n_true)
            rec_r = {
                "direction": "train_B_generate_smoothed_A",
                "n_toys": n_toys,
                "successful_toys": nok_r,
                "failure_fraction": float(fl_c / max(n_toys, 1)),
                "per_w_bin": [
                    {
                        "w_low_GeV": float(w_arr[b]),
                        "w_high_GeV": float(w_arr[b + 1]),
                        "truth_pb": float(truth_rev_pb[b]),
                        "toy_mean_pb": float(m_r[b]),
                        "toy_sd_pb": float(sd_r[b]),
                        "standardized_bias": float((m_r[b] - truth_rev_pb[b]) / max(sd_r[b], 1e-12)),
                        "delta1_coverage": float(cov_r[b]),
                        "coverage_mc_se": float(cov_se_r[b]),
                        "zero_boundary_fraction": float(zf_r[b]),
                    }
                    for b in range(n_true)
                ],
            }
            if tag_m == "joint":
                rev_joint_summary = rec_r
            else:
                rev_twostep_summary = rec_r

    def _summarize_toys(
        draws_list: list[np.ndarray],
        cov_counts: np.ndarray,
        n_fail: int,
        asimov_A_to_B: list[float],
        asimov_B_to_A: list[float],
        distorted_map: dict[str, Any],
        rev_summary: dict[str, Any] | None,
    ) -> dict[str, Any]:
        n_ok = len(draws_list)
        arr = np.asarray(draws_list, dtype=float) if n_ok else np.zeros((0, n_true))
        means = arr.mean(axis=0) if n_ok else np.full(n_true, np.nan)
        sds = arr.std(axis=0, ddof=1) if n_ok > 1 else np.ones(n_true)
        biases = means - truth_fwd_pb
        std_biases = biases / np.maximum(sds, 1e-12)
        zero_frac = np.mean(arr <= 1e-6, axis=0) if n_ok else np.ones(n_true)
        cov = cov_counts / max(n_ok, 1)
        cov_se = np.sqrt(cov * (1.0 - cov) / max(n_ok, 1))
        quants = (
            np.quantile(arr, [0.1586552539, 0.5, 0.8413447461], axis=0).T.tolist()
            if n_ok
            else [[None, None, None]] * n_true
        )

        swap_fwd_pull = (np.asarray(asimov_A_to_B, dtype=float) - truth_fwd_pb) / np.maximum(sds, 1e-12)
        swap_rev_pull = (np.asarray(asimov_B_to_A, dtype=float) - truth_rev_pb) / np.maximum(sds, 1e-12)
        max_distort_pull = np.max(
            [
                np.abs(np.asarray(d["shift_vs_truth_pb"], dtype=float)) / np.maximum(sds, 1e-12)
                for d in distorted_map.values()
            ],
            axis=0,
        )
        pauli_pull = (
            np.abs(
                np.asarray(
                    distorted_map["pauli_detector_2d_w_mass"]["shift_vs_truth_pb"], dtype=float
                )
            )
            / np.maximum(sds, 1e-12)
            if "pauli_detector_2d_w_mass" in distorted_map
            else np.zeros(n_true, dtype=float)
        )

        gates = {
            "all_toys_converged": bool(n_fail == 0 and n_ok >= 100),
            "toy_standardized_bias_le_0p30": bool(np.all(np.abs(std_biases) <= 0.30)),
            "disjoint_swap_pull_le_0p35": bool(
                np.all(np.abs(swap_fwd_pull) <= 0.35) and np.all(np.abs(swap_rev_pull) <= 0.35)
            ),
            "distorted_shape_pull_le_0p35": bool(np.all(max_distort_pull <= 0.35)),
            "zero_boundary_fraction_le_0p05": bool(np.all(zero_frac <= 0.05)),
            "delta1_coverage_in_0p58_0p80": bool(np.all((cov >= 0.58) & (cov <= 0.80))),
        }
        failed_gates = [k for k, ok in gates.items() if not ok]
        status = "PASS_CONDITIONAL" if not failed_gates else "CONDITIONAL_PROJECTION_NOT_VALIDATED"

        per_bin = []
        for b in range(n_true):
            rec_b: dict[str, Any] = {
                "w_low_GeV": float(w_arr[b]),
                "w_high_GeV": float(w_arr[b + 1]),
                "truth_pb": float(truth_fwd_pb[b]),
                "asimov_A_to_B_pb": float(asimov_A_to_B[b]),
                "asimov_B_to_A_swapped_truth_pb": float(truth_rev_pb[b]),
                "asimov_B_to_A_swapped_pb": float(asimov_B_to_A[b]),
                "toy_mean_pb": float(means[b]),
                "mean_bias_pb": float(biases[b]),
                "toy_sd_pb": float(sds[b]),
                "standardized_bias": float(std_biases[b]),
                "disjoint_A_to_B_pull_over_sd": float(swap_fwd_pull[b]),
                "disjoint_B_to_A_pull_over_sd": float(swap_rev_pull[b]),
                "pauli_detector_2d_pull_over_sd": float(pauli_pull[b]),
                "max_distorted_shape_pull_over_sd": float(max_distort_pull[b]),
                "quantiles_16_50_84_pb": quants[b],
                "delta1_coverage": float(cov[b]),
                "coverage_mc_se": float(cov_se[b]),
                "zero_boundary_fraction": float(zero_frac[b]),
            }
            if rev_summary is not None:
                rb = rev_summary["per_w_bin"][b]
                rec_b["reverse_B_to_A_delta1_coverage"] = rb["delta1_coverage"]
                rec_b["reverse_B_to_A_coverage_mc_se"] = rb["coverage_mc_se"]
                rec_b["reverse_B_to_A_standardized_bias"] = rb["standardized_bias"]
                rec_b["reverse_B_to_A_zero_boundary_fraction"] = rb["zero_boundary_fraction"]
            per_bin.append(rec_b)
        out_s: dict[str, Any] = {
            "validation_status": status,
            "gates": gates,
            "failed_gates": failed_gates,
            "n_toys": n_toys,
            "successful_toys": n_ok,
            "failure_fraction": float(n_fail / max(n_toys, 1)),
            "per_w_bin": per_bin,
        }
        if rev_summary is not None:
            out_s["reverse_B_to_A_toy_summary"] = rev_summary
        return out_s

    joint_summary = _summarize_toys(
        joint_draws,
        joint_cov_truth,
        joint_failures,
        joint_A_to_B["unfolded_1S_pb"],
        joint_B_to_A_swapped["unfolded_1S_pb"],
        joint_distorted,
        rev_joint_summary,
    )
    twostep_summary = _summarize_toys(
        twostep_draws,
        twostep_cov_truth,
        twostep_failures,
        twostep_A_to_B["unfolded_1S_pb"],
        twostep_B_to_A_swapped["unfolded_1S_pb"],
        twostep_distorted,
        rev_twostep_summary,
    )

    overall_valid = (
        joint_summary["validation_status"] == "PASS_CONDITIONAL"
        and twostep_summary["validation_status"] == "PASS_CONDITIONAL"
    )
    return {
        "study_key": label,
        "energy": energy,
        "setting": setting,
        "luminosity_invfb": float(luminosity_invfb),
        "narrow_response_window_sigma": float(reco_mass_window_sigma),
        "max_chunk_index": max_chunk_index,
        "w_edges_GeV": w_arr.tolist(),
        "mass_edges_GeV": MASS_EDGES_50.tolist(),
        "overall_validation_status": (
            "PASS_CONDITIONAL" if overall_valid else "CONDITIONAL_PROJECTION_NOT_VALIDATED"
        ),
        "disjoint_bh_provenance": {
            k: {
                "parity": v["parity"],
                "total_8_12_expected": float(v["expected"].sum()),
                "in_1s_window_expected": v["in_1s_window_expected"].tolist(),
                "in_1s_window_mc_sd": v["in_1s_window_mc_sd"].tolist(),
                "denominators": v["denominators"],
            }
            for k, v in bh_halves.items()
        },
        "heldout_truth_1S_pb": truth_fwd_pb.tolist(),
        "swapped_truth_1S_pb": truth_rev_pb.tolist(),
        "joint_mass_and_w_response_extraction": {
            "matched_shape_asimov": joint_matched,
            "disjoint_A_to_B_raw": joint_A_to_B,
            "disjoint_A_to_B_smoothed": joint_A_to_B_sm,
            "disjoint_B_to_A_swapped_raw": joint_B_to_A_swapped,
            "bandwidth_sensitivity_A_to_B": joint_bandwidths,
            "distorted_continuum_tests": joint_distorted,
            "toy_and_gate_summary": joint_summary,
        },
        "twostep_per_w_mass_fit_covariance_unfolding": {
            "disjoint_A_to_B_raw": twostep_A_to_B,
            "disjoint_B_to_A_swapped_raw": twostep_B_to_A_swapped,
            "distorted_continuum_tests": twostep_distorted,
            "toy_and_gate_summary": twostep_summary,
        },
    }


def run_filtered_w_closure_suite(
    *,
    fiducial_variant_dir: Path,
    output_path: Path,
    n_toys: int = 400,
    seed: int = 20261213,
) -> dict[str, Any]:
    _require_tagged_proton_selection_env()
    benchmark = json.loads(BENCHMARK.read_text())
    cfg_275 = json.loads((REPO / "analysis/config/reoptimization_9x275_wy.json").read_text())
    cfg_130 = json.loads(
        (REPO / "extensions/reoptimization_9x130/reoptimization_9x130.json").read_text()
    )

    tpl_dir = fiducial_variant_dir / "bh_templates"
    cand_dir = fiducial_variant_dir / "bh_candidates"
    tag_runs = fiducial_variant_dir / "workspaces/tagged/results/generated/runs"

    sig_roots = {
        "9x275": {
            "1S": tag_runs / "rematch275-L2p5-1s/artifacts/inputs/9x275_normalized.root",
            "2S": tag_runs / "rematch275-prep-2s/artifacts/inputs/9x275_normalized.root",
            "3S": tag_runs / "rematch275-prep-3s/artifacts/inputs/9x275_normalized.root",
        },
        "9x130": {
            "1S": tag_runs / "rematch130-L1-1s/artifacts/inputs/9x130_normalized.root",
            "2S": tag_runs / "rematch130-L1-2s/artifacts/inputs/9x130_normalized.root",
            "3S": tag_runs / "rematch130-L1-3s/artifacts/inputs/9x130_normalized.root",
        },
    }
    tpl_paths = {
        "9x275": {
            h: tpl_dir / f"9x275-hiacc_tagged_{h}.json" for h in ("hminus", "hplus")
        },
        "9x130": {
            h: tpl_dir / f"9x130_tagged_{h}.json" for h in ("hminus", "hplus")
        },
    }
    cand_paths = {
        "9x275": {
            h: cand_dir / f"9x275-hiacc_{h}.npz" for h in ("hminus", "hplus")
        },
        "9x130": {
            h: cand_dir / f"9x130_{h}.npz" for h in ("hminus", "hplus")
        },
    }

    studies_spec = [
        (
            "9x275_native_5bin_win3sig_L2p5",
            "9x275",
            "9x275-hiacc",
            cfg_275,
            [20.0, 50.0, 55.0, 60.0, 65.0, 100.0],
            2.5,
            3.0,
            seed + 11,
        ),
        (
            "9x275_reopt_5bin_win2sig_L2p5",
            "9x275",
            "9x275-hiacc",
            cfg_275,
            [20.0, 50.0, 55.0, 65.0, 70.0, 100.0],
            2.5,
            2.0,
            seed + 17,
        ),
        (
            "9x275_reopt_4bin_win2sig_L2p5",
            "9x275",
            "9x275-hiacc",
            cfg_275,
            [20.0, 45.0, 55.0, 70.0, 100.0],
            2.5,
            2.0,
            seed + 22,
        ),
        (
            "9x130_reopt_3bin_win2sig_L10",
            "9x130",
            "9x130",
            cfg_130,
            [20.0, 40.0, 50.0, 70.0],
            10.0,
            2.0,
            seed + 33,
        ),
    ]

    studies_out: dict[str, Any] = {}
    for skey, energy, setting, bcfg, wedges, lumi, wsig, s_i in studies_spec:
        print(f"[w-fiducial-closure] Running {skey} ({n_toys} fwd + {n_toys} rev toys)...", flush=True)
        res = _run_one_w_grid_study(
            label=skey,
            energy=energy,
            setting=setting,
            base_cfg=bcfg,
            w_edges=wedges,
            luminosity_invfb=lumi,
            reco_mass_window_sigma=wsig,
            template_paths=tpl_paths[energy],
            candidate_npz_paths=cand_paths[energy],
            signal_norm_roots=sig_roots[energy],
            rates_e=benchmark["samples"][energy],
            n_toys=n_toys,
            seed=s_i,
        )
        j_st = res["joint_mass_and_w_response_extraction"]["toy_and_gate_summary"]["validation_status"]
        t_st = res["twostep_per_w_mass_fit_covariance_unfolding"]["toy_and_gate_summary"]["validation_status"]
        print(
            f"  -> {skey}: overall={res['overall_validation_status']} (joint={j_st}, twostep={t_st})",
            flush=True,
        )
        studies_out[skey] = res

    # Equal-statistics 20-chunk (10 even vs 10 odd per helicity) diagnostic isolating daughter-fiducial cuts
    pilot_iso_summary = None
    tpl_275_hm = json.loads(tpl_paths["9x275"]["hminus"].read_text())
    if len(tpl_275_hm.get("chunks", [])) >= 20:
        print("[w-fiducial-closure] Running equal-statistics 20-chunk cut-isolation check...", flush=True)
        iso_res = _run_one_w_grid_study(
            label="9x275_equal_stat_20chunk_filtered_5bin_win3sig_L2p5",
            energy="9x275",
            setting="9x275-hiacc",
            base_cfg=cfg_275,
            w_edges=[20.0, 50.0, 55.0, 60.0, 65.0, 100.0],
            luminosity_invfb=2.5,
            reco_mass_window_sigma=3.0,
            template_paths=tpl_paths["9x275"],
            candidate_npz_paths=cand_paths["9x275"],
            signal_norm_roots=sig_roots["9x275"],
            rates_e=benchmark["samples"]["9x275"],
            n_toys=min(int(n_toys), 200),
            seed=seed + 99,
            max_chunk_index=20,
            run_reverse_toys=False,
        )
        b4_j = iso_res["joint_mass_and_w_response_extraction"]["toy_and_gate_summary"]["per_w_bin"][-1]
        b4_t = iso_res["twostep_per_w_mass_fit_covariance_unfolding"]["toy_and_gate_summary"]["per_w_bin"][-1]
        pilot_iso_summary = {
            "description": (
                "Equal-statistics 20-chunk (10 even vs 10 odd chunks per helicity, matching the 20-file "
                "pilot sample size) daughter-fiducial W_gp test in [65, 100] GeV, separating the fiducial "
                "cut effect from the 20 -> 1,000 file BH statistics expansion."
            ),
            "old_20file_unfiltered_pilot_reference": {
                "matched_poisson_toy_zero_boundary_fraction_65_100": 0.031,
                "chunk_resampling_zero_boundary_fraction_65_100": 0.443,
                "source": "analysis/data/bh_pilot/w_closure_9x275.json",
            },
            "filtered_20chunk_disjoint_10v10_65_100_GeV": {
                "truth_pb": b4_j["truth_pb"],
                "joint_asimov_A_to_B_pb": b4_j["asimov_A_to_B_pb"],
                "joint_asimov_B_to_A_pb": b4_j["asimov_B_to_A_swapped_pb"],
                "joint_zero_boundary_fraction": b4_j["zero_boundary_fraction"],
                "joint_delta1_coverage": b4_j["delta1_coverage"],
                "twostep_asimov_A_to_B_pb": b4_t["asimov_A_to_B_pb"],
                "twostep_asimov_B_to_A_pb": b4_t["asimov_B_to_A_swapped_pb"],
                "twostep_zero_boundary_fraction": b4_t["zero_boundary_fraction"],
                "twostep_delta1_coverage": b4_t["delta1_coverage"],
            },
        }

    payload: dict[str, Any] = {
        "selection": {
            "proton_tagged": True,
            "proton_selection_env_mode": proton_selection_metadata()["mode"],
            "min_daughter_pT_GeV": MIN_DAUGHTER_PT_GEV,
            "max_abs_deta_ee": MAX_ABS_DETA_EE,
            "bh_split": "500 even chunks vs 500 odd chunks within each helicity with separate generated_sumw/sumw2 denominators",
            "signal_split": "Deterministic row-level 50/50 train vs heldout split with full A <-> B swap",
        },
        "benchmark_sha256": _sha256(BENCHMARK),
        "n_toys": int(n_toys),
        "seed": int(seed),
        "studies": studies_out,
    }
    if pilot_iso_summary is not None:
        payload["equal_statistics_20chunk_pilot_cut_isolation"] = pilot_iso_summary
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n")
    return payload


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--fiducial-variant-dir",
        type=Path,
        default=REPO / "work/offline_studies/fiducial_nominal",
    )
    p.add_argument(
        "--output",
        type=Path,
        default=REPO / "analysis/data/bh_yee_fiducial/w_disjoint_closure.json",
    )
    p.add_argument("--toys", type=int, default=400)
    p.add_argument("--seed", type=int, default=20261213)
    args = p.parse_args(argv)
    run_filtered_w_closure_suite(
        fiducial_variant_dir=args.fiducial_variant_dir,
        output_path=args.output,
        n_toys=args.toys,
        seed=args.seed,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
