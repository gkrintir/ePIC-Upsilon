#!/usr/bin/env python3
"""Inclusive 10 fb^-1 two-energy (9x130 vs 9x275) Signal + Bethe–Heitler comparison (AN Figs. 10–12).

Evaluates reconstructed Signal, Bethe–Heitler continuum, and Signal + BH distributions
across the AN Figs. 10–12 observable panels (quarkonium kinematics, decay leptons,
scattered electron & tracking, and |t| estimators including projective |t|) at both
beam energies, for both the full 8–12 GeV mass range and ±2σ/±3σ state peak windows.
"""
from __future__ import annotations

from pathlib import Path
import sys
from typing import Any

import numpy as np
import uproot

REPO = Path(__file__).resolve().parents[3]
if str(REPO / "analysis/scripts") not in sys.path:
    sys.path.insert(0, str(REPO / "analysis/scripts"))

from projected_intervals import DEFAULT_COVERAGE, expected_count_intervals

STATES = ("1S", "2S", "3S")
MASSES = {"1S": 9.46030, "2S": 10.02326, "3S": 10.35520}
SIGMAS = {"1S": 0.053, "2S": 0.056, "3S": 0.059}
Q2_CUTS = {"1S": 1.0, "2S": 0.01, "3S": 0.01}
W_WINDOWS = {"9x130": (20.0, 70.0), "9x275": (20.0, 100.0)}


def panel_specs(max_w: float = 100.0, ee: float = 9.0) -> dict[str, list[dict[str, Any]]]:
    """Observable bin grids matching analysis/scripts/reporting/render_note_kinematics.py."""
    return {
        "quarkonium": [
            {"branch": "reco_mass", "edges": np.linspace(8.0, 12.0, 81), "density": False, "projective": False},
            {"branch": "reco_pT", "edges": np.linspace(0.0, 2.0, 51), "density": False, "projective": False},
            {"branch": "reco_y", "edges": np.linspace(-4.0, 4.0, 51), "density": False, "projective": False},
            {"branch": "reco_W", "edges": np.linspace(0.0, max_w, 51), "density": False, "projective": False},
        ],
        "decay": [
            {"branch": "reco_ePlus_pT", "edges": np.linspace(0.0, 10.0, 51), "density": False, "projective": False},
            {"branch": "reco_ePlus_eta", "edges": np.linspace(-4.0, 4.0, 51), "density": False, "projective": False},
            {"branch": "reco_decay_eMinus_pT", "edges": np.linspace(0.0, 10.0, 51), "density": False, "projective": False},
            {"branch": "reco_decay_eMinus_eta", "edges": np.linspace(-4.0, 4.0, 51), "density": False, "projective": False},
        ],
        "scattered": [
            {"branch": "reco_scat_eMinus_E", "edges": np.linspace(0.0, ee * 1.15, 51), "density": False, "projective": False},
            {"branch": "reco_scat_eMinus_eta", "edges": np.linspace(-12.0, 4.0, 65), "density": False, "projective": False},
            {"branch": "reco_nTracks_Central", "edges": np.linspace(-0.5, 14.5, 16), "density": False, "projective": False},
            {"branch": "reco_nTracks_Tagger", "edges": np.linspace(-0.5, 7.5, 9), "density": False, "projective": False},
        ],
        "estimators": [
            {"branch": "reco_t_eX", "edges": np.linspace(0.0, 5.0, 51), "density": True, "projective": False},
            {"branch": "reco_t_BABE", "edges": np.linspace(0.0, 5.0, 51), "density": True, "projective": False},
            {"branch": "reco_t_eXBABE", "edges": np.linspace(0.0, 5.0, 51), "density": True, "projective": False},
            {"branch": "reco_t_proj", "edges": np.linspace(0.0, 5.0, 51), "density": True, "projective": True},
            {"branch": "reco_pT2", "edges": np.linspace(0.0, 5.0, 51), "density": True, "projective": False},
        ],
    }


def _load_signal_inclusive(norm_root: Path, state: str, energy: str, target_lumi: float) -> dict[str, np.ndarray]:
    with uproot.open(norm_root) as src:
        norm = __import__("json").loads(str(src["framework_normalization"]))
        source_lumi = float(norm["luminosity_invfb"])
        tree = src["UpsilonTree"]
        data = {k: np.asarray(tree[k].array(library="np"), dtype=np.float64) for k in tree.keys()}
    scale = float(target_lumi) / source_lumi
    data["scaled_weight"] = data["weight"] * scale
    data["scaled_weight_proj"] = data["weight_proj"] * scale
    data["reco_pT2"] = data["reco_pT"] ** 2

    wmin, wmax = W_WINDOWS[energy]
    q2_cut = Q2_CUTS[state]
    mass0 = MASSES[state]
    truth = (
        np.isfinite(data["weight"])
        & (data["weight"] >= 0.0)
        & np.isfinite(data["true_mass"])
        & (np.abs(data["true_mass"] - mass0) <= 0.2)
        & np.isfinite(data["true_Q2"])
        & (data["true_Q2"] >= 0.0)
        & (data["true_Q2"] <= q2_cut)
    )
    selected = (
        truth
        & np.isfinite(data["reco_mass"])
        & (data["reco_mass"] >= 8.0)
        & (data["reco_mass"] <= 12.0)
        & np.isfinite(data["reco_W"])
        & (data["reco_W"] >= wmin)
        & (data["reco_W"] <= wmax)
        & np.isfinite(data["sigma_epz"])
        & (np.abs(data["sigma_epz"] - 18.0) <= 1.8)
    )
    data["selected_8_12"] = selected
    return data


def _bh_inclusive_weights(
    bh_streams: dict[str, dict[str, Any]],
    rates: dict[str, dict[str, float]],
    energy: str,
    target_lumi: float,
    bh_scale: float,
) -> dict[str, np.ndarray]:
    """Merge hminus and hplus BH candidates with per-event projected event weights."""
    wmin, wmax = W_WINDOWS[energy]
    cols: dict[str, list[np.ndarray]] = {}
    weights_list = []
    weights_proj_list = []
    gen_meta = {}

    sample_keys = [
        k for k in bh_streams["hminus"]
        if k not in ("generated_sumw", "generated_sumw2", "n_generated", "chunk_index")
    ]
    for k in sample_keys:
        cols[k] = []

    for h in ("hminus", "hplus"):
        cands = bh_streams[h]
        sigma_pb = float(rates[h]["cross_section_pb"]) * float(bh_scale)
        gen_sumw = float(cands["generated_sumw"])
        fw = np.asarray(cands["foam_weight"], dtype=np.float64)
        ev_weight = (0.5 * float(target_lumi) * 1000.0) * sigma_pb * (fw / gen_sumw)
        ps = np.asarray(cands["proj_scale"], dtype=np.float64)
        weights_list.append(ev_weight)
        weights_proj_list.append(ev_weight * ps)
        for k in sample_keys:
            cols[k].append(np.asarray(cands[k], dtype=np.float64))
        gen_meta[h] = {"sigma_pb_scaled": sigma_pb, "generated_sumw": gen_sumw}

    merged = {k: np.concatenate(v, axis=0) for k, v in cols.items()}
    merged["scaled_weight"] = np.concatenate(weights_list, axis=0)
    merged["scaled_weight_proj"] = np.concatenate(weights_proj_list, axis=0)
    merged["reco_pT2"] = merged["reco_pT"] ** 2
    merged["selected_8_12"] = (
        np.isfinite(merged["reco_mass"])
        & (merged["reco_mass"] >= 8.0)
        & (merged["reco_mass"] <= 12.0)
        & np.isfinite(merged["reco_W"])
        & (merged["reco_W"] >= wmin)
        & (merged["reco_W"] <= wmax)
        & np.isfinite(merged["sigma_epz"])
        & (np.abs(merged["sigma_epz"] - 18.0) <= 1.8)
    )
    return merged


def _hist_1d(
    data: dict[str, np.ndarray],
    mask: np.ndarray,
    branch: str,
    edges: np.ndarray,
    projective: bool,
    density: bool,
) -> tuple[np.ndarray, np.ndarray]:
    vals = data[branch]
    w = data["scaled_weight_proj"] if projective else data["scaled_weight"]
    ok = mask & np.isfinite(vals) & (vals > -900.0) & np.isfinite(w) & (w >= 0.0)
    if projective:
        ok &= w > 0.0
    hist, _ = np.histogram(vals[ok], bins=edges, weights=w[ok])
    mc_var, _ = np.histogram(vals[ok], bins=edges, weights=w[ok] ** 2)
    div = np.diff(edges) if density else np.ones(len(edges) - 1, dtype=float)
    return hist / div, np.sqrt(mc_var) / div


def compare_two_energies_inclusive_bh(
    signal_roots: dict[str, dict[str, Path]],
    bh_by_energy: dict[str, dict[str, dict[str, Any]]],
    benchmark: dict[str, Any],
    *,
    luminosity_invfb: float = 10.0,
    bh_scale: float = 1.0,
) -> dict[str, Any]:
    """Compare 9x130 and 9x275 inclusive kinematics at 10 fb^-1 with Bethe–Heitler included."""
    sig_data = {
        energy: {
            s: _load_signal_inclusive(signal_roots[energy][s], s, energy, luminosity_invfb)
            for s in STATES
        }
        for energy in ("9x130", "9x275")
    }
    bh_data = {
        energy: _bh_inclusive_weights(
            bh_by_energy[energy],
            benchmark["samples"][energy],
            energy,
            luminosity_invfb,
            bh_scale,
        )
        for energy in ("9x130", "9x275")
    }

    # Integrated yield summaries across full 8–12 GeV and ±2σ / ±3σ state mass windows
    yield_table = {}
    for energy in ("9x130", "9x275"):
        bh_d = bh_data[energy]
        bh_full = float(bh_d["scaled_weight"][bh_d["selected_8_12"]].sum())
        sig_by_state = {
            s: float(sig_data[energy][s]["scaled_weight"][sig_data[energy][s]["selected_8_12"]].sum())
            for s in STATES
        }
        windows = {}
        for s in STATES:
            windows[s] = {}
            for k_sig in (2.0, 3.0):
                lo = MASSES[s] - k_sig * SIGMAS[s]
                hi = MASSES[s] + k_sig * SIGMAS[s]
                sd = sig_data[energy][s]
                s_win = float(
                    sd["scaled_weight"][
                        sd["selected_8_12"] & (sd["reco_mass"] >= lo) & (sd["reco_mass"] <= hi)
                    ].sum()
                )
                b_win = float(
                    bh_d["scaled_weight"][
                        bh_d["selected_8_12"] & (bh_d["reco_mass"] >= lo) & (bh_d["reco_mass"] <= hi)
                    ].sum()
                )
                windows[s][f"pm_{int(k_sig)}sigma"] = {
                    "mass_GeV": [lo, hi],
                    "signal_expected": s_win,
                    "bh_expected": b_win,
                    "s_over_s_plus_b": s_win / (s_win + b_win) if (s_win + b_win) > 0 else 0.0,
                    "s_over_sqrt_s_plus_b": s_win / np.sqrt(s_win + b_win) if (s_win + b_win) > 0 else 0.0,
                }
        yield_table[energy] = {
            "signal_8_12_by_state": sig_by_state,
            "signal_8_12_total": float(sum(sig_by_state.values())),
            "bh_8_12_total": bh_full,
            "signal_plus_bh_8_12_total": float(sum(sig_by_state.values()) + bh_full),
            "peak_windows": windows,
        }

    # Binned AN Figs. 10–12 distributions (both 8–12 GeV and ±2σ Υ(1S) window)
    specs = panel_specs(max_w=100.0, ee=9.0)
    panels_out: dict[str, Any] = {}
    for window_label, mass_bounds in (
        ("full_8_12_GeV", (8.0, 12.0)),
        ("upsilon_1S_pm_2sigma", (MASSES["1S"] - 2 * SIGMAS["1S"], MASSES["1S"] + 2 * SIGMAS["1S"])),
        ("upsilon_1S_pm_3sigma", (MASSES["1S"] - 3 * SIGMAS["1S"], MASSES["1S"] + 3 * SIGMAS["1S"])),
    ):
        panels_out[window_label] = {}
        lo_m, hi_m = mass_bounds
        for group, group_specs in specs.items():
            panels_out[window_label][group] = {}
            for sp in group_specs:
                br = sp["branch"]
                edges = sp["edges"]
                proj = sp["projective"]
                dens = sp["density"]
                per_e = {}
                for energy in ("9x130", "9x275"):
                    # Sum 1S+2S+3S signal in the window, plus 1S-only signal, plus BH
                    s_1s_d = sig_data[energy]["1S"]
                    m_1s = s_1s_d["selected_8_12"] & (s_1s_d["reco_mass"] >= lo_m) & (s_1s_d["reco_mass"] <= hi_m)
                    h_1s, _ = _hist_1d(s_1s_d, m_1s, br, edges, proj, dens)

                    h_all_sig = np.zeros(len(edges) - 1, dtype=float)
                    for st in STATES:
                        sd = sig_data[energy][st]
                        ms = sd["selected_8_12"] & (sd["reco_mass"] >= lo_m) & (sd["reco_mass"] <= hi_m)
                        hs, _ = _hist_1d(sd, ms, br, edges, proj, dens)
                        h_all_sig += hs

                    bd = bh_data[energy]
                    mb = bd["selected_8_12"] & (bd["reco_mass"] >= lo_m) & (bd["reco_mass"] <= hi_m)
                    h_bh, e_bh_mc = _hist_1d(bd, mb, br, edges, proj, dens)
                    h_tot = h_all_sig + h_bh

                    entry_e: dict[str, Any] = {
                        "signal_1S": h_1s.tolist(),
                        "signal_all_states": h_all_sig.tolist(),
                        "bh": h_bh.tolist(),
                        "bh_mc_error": e_bh_mc.tolist(),
                        "signal_plus_bh": h_tot.tolist(),
                    }
                    if not proj:
                        div = np.diff(edges) if dens else np.ones(len(edges) - 1, dtype=float)
                        counts_tot = h_tot * div
                        iv = expected_count_intervals(
                            counts_tot, coverage=DEFAULT_COVERAGE, method="median_garwood"
                        )
                        entry_e["signal_plus_bh_garwood_lower"] = (iv["lower"] / div).tolist()
                        entry_e["signal_plus_bh_garwood_upper"] = (iv["upper"] / div).tolist()
                    per_e[energy] = entry_e

                panels_out[window_label][group][br] = {
                    "edges": edges.tolist(),
                    "density": dens,
                    "projective": proj,
                    "energies": per_e,
                }

    return {
        "selection": "inclusive",
        "luminosity_invfb": float(luminosity_invfb),
        "bh_scale": float(bh_scale),
        "yield_summary": yield_table,
        "panels": panels_out,
    }
