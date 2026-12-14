#!/usr/bin/env python3
"""Run the complete ECAL-rematched fEMC descoping study including Bethe–Heitler background.

Executes and records across all four fEMC configurations — ``nominal``,
``remove_outer`` (1.375 <= eta_track < 1.671, cluster split eta_cl = 1.68),
``half_plane`` (legacy ``keep_xpos`` / ``keep_yneg`` 180-deg half-plane), and
``remove_inner`` (eta_track >= 1.671):
  1. Official 2D (x_B, Q^2) and (x_V, Q^2) selected-yield loss audits using the
     preserved ``analysis/scripts/validation/plot_femc_xq2.py`` engine across all
     three states (1S, 2S, 3S) and both beam energies (9x130, 9x275 at 10 fb^-1,
     proton-tagged) for both the unfiltered ECAL-rematched (EICrecon #3011) tuples
     and the spike-free offline daughter-fiducial selection, including ``half_plane``.
  2. Exact azimuthal-isotropy expectation for half-plane fEMC descoping
     (``keep_xpos`` / ``keep_yneg``) derived event-by-event from the transverse
     two-body opening angle cos(Delta phi_ee) = (p_{T,ee}^2 - p_{T,e+}^2 - p_{T,e-}^2)
     / (2 p_{T,e+} p_{T,e-}) and barrel-vs-fEMC daughter occupancy, cross-checked
     against the realized tuple workspace.
  3. Full Signal + Bethe–Heitler 3-state DSCB + exponential continuum mass fits
     (with Poisson toy validation), inclusive two-energy comparisons, and
     background-aware differential unfolding (p_T^2, y) across all four scenarios
     (``nominal``, ``remove_outer``, ``half_plane``, ``remove_inner``).
  4. Detailed BH-vs-signal selectivity (R_{B/S} = r_BH / r_S) and effective
     performance-loss audit identifying every global and differential (y, W, p_T^2)
     regime where descoping favors background over signal (R_{B/S} > 1) and pushes
     effective luminosity loss 1 - (Z / Z_nom)^2 above raw signal loss 1 - r_S.
  5. Publication-quality 6-panel summary figure
     ``docs/plots/femc-descoping-signal-plus-bh.png`` keeping ``half_plane`` in all
     panels and visualizing R_{B/S} > 1 and effective luminosity loss vs y_Upsilon.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import csv
import hashlib
import json
import math
import multiprocessing
from pathlib import Path
import sys
import time
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import uproot

REPO = Path(__file__).resolve().parents[3]
for sub in (
    "",
    "analysis/scripts",
    "analysis/scripts/validation",
    "analysis/scripts/background",
    "analysis/workflow",
    "plotting",
):
    p = str(REPO / sub) if sub else str(REPO)
    if p not in sys.path:
        sys.path.insert(0, p)

import plot_femc_xq2
from prepare_offline_fiducial_and_femc import (
    ENERGIES,
    FEMC_BARREL_ENDCAP_TRACK_ETA,
    FEMC_SCENARIOS,
    FEMC_SPLIT_CLUSTER_ETA,
    FEMC_SPLIT_TRACK_ETA,
    MAX_ABS_DETA_EE,
    MIN_DAUGHTER_PT_GEV,
    SIGNAL_SPECS,
    STATES,
    daughter_fiducial_mask,
    femc_acceptance_mask,
    variant_key,
)
from production.bh_template import selection_bins
from render_signal_bh_figures import _dense_mass_curves
from run_full_yee_with_bh import (
    BENCHMARK_PATH,
    PAPER_DIFF_AUDIT,
    QED_VALIDATION_PATH,
    REOPT_9X130_CFG,
    REOPT_9X275_CFG,
    _execute_one_diff_run,
    _sha256,
    run_all as run_yee_stages,
)
from upsilon_esr.common import draw_intervals, set_style


FEMC_XQ2_CFG_PATH = REPO / "analysis/config/femc_xq2.json"
DESCOPED_SCENARIOS = ("remove_outer", "half_plane", "remove_inner")

SCENARIO_COLORS = {
    "nominal": "#1f2428",
    "remove_outer": "#0072B2",
    "half_plane": "#E69F00",
    "remove_inner": "#D55E00",
}
SCENARIO_LABELS = {
    "nominal": "Nominal fEMC",
    "remove_outer": r"Remove outer ($1.38 \leq \eta_{\mathrm{cl}} < 1.68$)",
    "half_plane": r"Half-plane ($x>0$ or $y<0$)",
    "remove_inner": r"Remove inner ($\eta_{\mathrm{cl}} \geq 1.68$)",
}
SCENARIO_SHORT_LABELS = {
    "nominal": "Nominal fEMC",
    "remove_outer": "Remove outer",
    "half_plane": "Half-plane ($x>0$/$y<0$)",
    "remove_inner": "Remove inner",
}


def _tuple_path(raw_root: Path, state: str, energy: str) -> Path:
    subdir = SIGNAL_SPECS[state]["subdir"]
    return raw_root / f"Upsilon{state}/{energy}/hiAcc/{subdir}/merged_Upsilon_final.root"


def run_official_femc_xq2_audits(
    offline_dir: Path,
    results_dir: Path,
) -> dict[str, Any]:
    """Run preserved plot_femc_xq2 engine across all states, energies, fiducial modes, and 4 scenarios."""
    catalog = json.loads(FEMC_XQ2_CFG_PATH.read_text())
    xq2_work = offline_dir / "femc_xq2_runs"
    summary: dict[str, Any] = {
        "engine": "analysis/scripts/validation/plot_femc_xq2.py",
        "catalog": "analysis/config/femc_xq2.json",
        "lumi_invfb": float(catalog["lumi_invfb"]),
        "selection_scope": catalog["selection_scope"],
        "cluster_eta_split": FEMC_SPLIT_CLUSTER_ETA,
        "track_eta_split": FEMC_SPLIT_TRACK_ETA,
        "barrel_endcap_track_eta": FEMC_BARREL_ENDCAP_TRACK_ETA,
        "modes": {},
    }

    base_cfg_keys = (
        "tree",
        "electron_energy",
        "truth_mass_window",
        "q2_edges",
        "xb_edges",
        "xv_edges",
        "normalization_source",
        "production_family",
    )

    for fiducial, mode_key in ((False, "unfiltered"), (True, "fiducial")):
        mode_out: dict[str, Any] = {}
        for state in STATES:
            state_spec = catalog["states"][state]
            mode_out[state] = {}
            for energy in ENERGIES:
                beam_spec = catalog["beams"][energy]
                out_dir = xq2_work / mode_key / f"Upsilon{state}_{energy}"
                audit_file = out_dir / "audit.json"

                samples_primary = []
                for scen in ("nominal", "remove_inner", "remove_outer"):
                    vkey = variant_key(fiducial, scen)
                    raw_base = offline_dir / "raw_tuples" / vkey
                    samples_primary.append(
                        {
                            "key": scen,
                            "label": {
                                "nominal": "Nominal fEMC",
                                "remove_inner": "Remove inner",
                                "remove_outer": "Remove outer",
                            }[scen],
                            "path": str(_tuple_path(raw_base, state, energy).resolve()),
                        }
                    )

                cfg = {k: catalog[k] for k in base_cfg_keys}
                cfg.update(beam_spec)
                cfg.update(
                    state=state,
                    energy_label=f"{energy} GeV",
                    visible_xsec_fb=state_spec["visible_xsec_fb"][energy],
                    q2_max=state_spec["q2_max"],
                    lumi_invfb=catalog["lumi_invfb"],
                    selection_scope=catalog["selection_scope"],
                    min_nominal_mc=catalog["min_nominal_mc"],
                    hash_inputs=False,
                    samples=samples_primary,
                )

                if audit_file.is_file():
                    audit = json.loads(audit_file.read_text())
                    if audit.get("status") not in ("PASS", "WARN"):
                        audit = plot_femc_xq2.run(cfg, out_dir)
                else:
                    audit = plot_femc_xq2.run(cfg, out_dir)

                # Run preserved plot_femc_xq2 engine on half_plane tuple via auxiliary 3-sample slot
                out_dir_hp = xq2_work / mode_key / f"Upsilon{state}_{energy}_half_plane"
                audit_file_hp = out_dir_hp / "audit.json"
                hp_raw_base = offline_dir / "raw_tuples" / variant_key(fiducial, "half_plane")
                samples_hp = [
                    samples_primary[0],
                    samples_primary[1],
                    {
                        "key": "remove_outer",
                        "label": "Half-plane (x>0 / y<0)",
                        "path": str(_tuple_path(hp_raw_base, state, energy).resolve()),
                    },
                ]
                cfg_hp = dict(cfg, samples=samples_hp)
                if audit_file_hp.is_file():
                    audit_hp = json.loads(audit_file_hp.read_text())
                    if audit_hp.get("status") not in ("PASS", "WARN"):
                        audit_hp = plot_femc_xq2.run(cfg_hp, out_dir_hp)
                else:
                    audit_hp = plot_femc_xq2.run(cfg_hp, out_dir_hp)

                by_sample = {s["key"]: s for s in audit["samples"]}
                hp_sample = {s["key"]: s for s in audit_hp["samples"]}["remove_outer"]
                by_sample["half_plane"] = dict(hp_sample, key="half_plane", label="Half-plane (x>0 / y<0)")

                nom_sel = int(by_sample["nominal"]["selected_rows"])
                nom_truth = int(by_sample["nominal"]["truth_rows"])
                nom_yield = float(by_sample["nominal"]["projected_selected_yield"])

                # Marginalize selected MC counts vs truth x_V from xv_q2_bins.csv across all 4 scenarios
                with (out_dir / "xv_q2_bins.csv").open(newline="") as f:
                    xv_rows = list(csv.DictReader(f))
                with (out_dir_hp / "xv_q2_bins.csv").open(newline="") as f:
                    xv_rows_hp = [r for r in csv.DictReader(f) if r["sample"] == "remove_outer"]

                xv_edges = [float(x) for x in audit["edges"]["xv"]]
                xv_profile = []
                for ix in range(len(xv_edges) - 1):
                    xlo, xhi = xv_edges[ix], xv_edges[ix + 1]
                    counts_s = {"nominal": 0, "remove_outer": 0, "half_plane": 0, "remove_inner": 0}
                    truth_nom = 0
                    for r in xv_rows:
                        if math.isclose(float(r["x_low"]), xlo, rel_tol=1e-9) and math.isclose(
                            float(r["x_high"]), xhi, rel_tol=1e-9
                        ):
                            sk = r["sample"]
                            counts_s[sk] += int(r["selected_mc"])
                            if sk == "nominal":
                                truth_nom += int(r["truth_mc"])
                    for r in xv_rows_hp:
                        if math.isclose(float(r["x_low"]), xlo, rel_tol=1e-9) and math.isclose(
                            float(r["x_high"]), xhi, rel_tol=1e-9
                        ):
                            counts_s["half_plane"] += int(r["selected_mc"])
                    c_nom = counts_s["nominal"]
                    xv_profile.append(
                        {
                            "xv_low": xlo,
                            "xv_high": xhi,
                            "truth_mc_in_q2_grid": truth_nom,
                            "selected_mc_nominal": c_nom,
                            "selected_mc_remove_outer": counts_s["remove_outer"],
                            "selected_mc_half_plane": counts_s["half_plane"],
                            "selected_mc_remove_inner": counts_s["remove_inner"],
                            "loss_percent_remove_outer": (
                                100.0 * (1.0 - counts_s["remove_outer"] / c_nom)
                                if c_nom > 0
                                else None
                            ),
                            "loss_percent_half_plane": (
                                100.0 * (1.0 - counts_s["half_plane"] / c_nom)
                                if c_nom > 0
                                else None
                            ),
                            "loss_percent_remove_inner": (
                                100.0 * (1.0 - counts_s["remove_inner"] / c_nom)
                                if c_nom > 0
                                else None
                            ),
                        }
                    )

                scen_metrics = {}
                for sk in FEMC_SCENARIOS:
                    sm = by_sample[sk]
                    sel_mc = int(sm["selected_rows"])
                    yld = float(sm["projected_selected_yield"])
                    scen_metrics[sk] = {
                        "ngen": int(sm["ngen"]),
                        "truth_mc": int(sm["truth_rows"]),
                        "selected_mc": sel_mc,
                        "conditional_efficiency": sel_mc / max(int(sm["truth_rows"]), 1),
                        "projected_yield_10invfb": yld,
                        "retention_vs_nominal": sel_mc / max(nom_sel, 1),
                        "relative_loss_percent": 100.0 * (1.0 - sel_mc / max(nom_sel, 1)),
                    }

                hp_tf = [
                    dict(c, sample="half_plane")
                    for c in audit_hp["truth_fraction_comparisons"]
                    if c.get("sample") == "remove_outer"
                ]
                hp_ts = [
                    dict(c, sample="half_plane")
                    for c in audit_hp["truth_comparisons"]
                    if c.get("sample") == "remove_outer"
                ]

                mode_out[state][energy] = {
                    "audit_status": audit["status"],
                    "half_plane_audit_status": audit_hp["status"],
                    "warnings": audit["warnings"],
                    "truth_fraction_comparisons": list(audit["truth_fraction_comparisons"]) + hp_tf,
                    "truth_shape_comparisons": list(audit["truth_comparisons"]) + hp_ts,
                    "q2_edges": audit["edges"]["q2"],
                    "xb_edges": audit["edges"]["xb"],
                    "xv_edges": xv_edges,
                    "nominal_truth_mc": nom_truth,
                    "nominal_selected_mc": nom_sel,
                    "nominal_projected_yield_10invfb": nom_yield,
                    "scenarios": scen_metrics,
                    "xv_marginal_loss_profile": xv_profile,
                }
        summary["modes"][mode_key] = mode_out

    cleaned_summary = plot_femc_xq2.clean_json(summary)
    results_dir.mkdir(parents=True, exist_ok=True)
    out_json = results_dir / "femc_xq2_loss_summary.json"
    out_json.write_text(json.dumps(cleaned_summary, indent=2, allow_nan=False) + "\n")
    return cleaned_summary


def _half_plane_pair_survival_prob(
    ep_eta: np.ndarray,
    em_eta: np.ndarray,
    ep_pt: np.ndarray,
    em_pt: np.ndarray,
    pair_pt: np.ndarray,
    *,
    eta_crack: float = FEMC_BARREL_ENDCAP_TRACK_ETA,
) -> tuple[np.ndarray, dict[str, float]]:
    """Exact azimuthal-isotropy survival probability under a 180-deg fEMC half-plane."""
    in_p = ep_eta >= float(eta_crack)
    in_m = em_eta >= float(eta_crack)
    n0 = (~in_p) & (~in_m)
    n1 = in_p ^ in_m
    n2 = in_p & in_m

    denom = np.maximum(2.0 * ep_pt * em_pt, 1e-12)
    cos_dphi = np.clip((pair_pt ** 2 - ep_pt ** 2 - em_pt ** 2) / denom, -1.0, 1.0)
    dphi = np.arccos(cos_dphi)
    # Exact measure of rotations phi_0 in [0, 2pi) placing two rays separated by dphi in (0, pi)
    p_both = np.clip((math.pi - dphi) / (2.0 * math.pi), 0.0, 0.5)

    prob = np.zeros_like(ep_eta, dtype=float)
    prob[n0] = 1.0
    prob[n1] = 0.5
    prob[n2] = p_both[n2]
    occ = {
        "frac_0_in_femc": float(np.mean(n0)) if len(n0) else 0.0,
        "frac_1_in_femc": float(np.mean(n1)) if len(n1) else 0.0,
        "frac_2_in_femc": float(np.mean(n2)) if len(n2) else 0.0,
        "mean_dphi_2_in_femc_rad": float(np.mean(dphi[n2])) if np.any(n2) else None,
        "mean_2_in_femc_survival_prob": float(np.mean(p_both[n2])) if np.any(n2) else 0.0,
    }
    return prob, occ


def compute_half_plane_geometry_audit(
    rematched_inputs: Path,
    bh_full_candidates_dir: Path,
) -> dict[str, Any]:
    """Compute exact azimuthal-isotropy expectation & phase-space selectivity profiles."""
    benchmark = json.loads(BENCHMARK_PATH.read_text())
    out: dict[str, Any] = {
        "method": (
            "Exact azimuthal-isotropy survival probability per event using transverse two-body "
            "opening angle cos(Delta phi_ee) = (pT_ee^2 - pT_e+^2 - pT_e-^2)/(2 pT_e+ pT_e-): "
            "P = 1 (0 daughters in fEMC), 1/2 (1 daughter in fEMC), (pi - Delta phi_ee)/(2 pi) "
            "(2 daughters in fEMC). Applies identically to keep_xpos (x>0) and keep_yneg (y<0)."
        ),
        "note_on_legacy_modes": (
            "DVMP_Upsilon_Analysis.C restricts keep_xpos and keep_yneg to legacy MC-assisted "
            "electron ID (ele_id_mode=legacy) and UpsilonTree omits electron phi branches; "
            "azimuthal symmetry makes their physical expectations identical and strictly "
            "calculable from stored (pT_ee, pT_e+, pT_e-, eta_e+, eta_e-)."
        ),
        "signal_proton_tagged": {},
        "bh_continuum_8_12_GeV": {},
        "phase_space_1S_pm2sigma_profiles": {},
    }

    # Preload BH candidate arrays once
    bh_cache: dict[str, dict[str, dict[str, np.ndarray]]] = {}
    for setting in ("9x130", "9x275-hiacc"):
        bh_cache[setting] = {}
        for h in ("hminus", "hplus"):
            with np.load(bh_full_candidates_dir / f"{setting}_{h}.npz", allow_pickle=False) as d:
                bh_cache[setting][h] = {k: d[k] for k in d.files}

    # Preload Signal arrays once across the 6 tuples
    branches = [
        "true_mass",
        "true_Q2",
        "true_W",
        "reco_mass",
        "reco_W",
        "reco_pT",
        "reco_y",
        "sigma_epz",
        "reco_topology",
        "reco_tagged_proton_p",
        "reco_ePlus_pT",
        "reco_ePlus_eta",
        "reco_decay_eMinus_pT",
        "reco_decay_eMinus_eta",
    ]
    sig_cache: dict[str, dict[str, dict[str, np.ndarray]]] = {}
    sig_n_gen: dict[str, dict[str, float]] = {}
    for energy in ENERGIES:
        sig_cache[energy] = {}
        sig_n_gen[energy] = {}
        for state in STATES:
            tpath = _tuple_path(rematched_inputs, state, energy)
            with uproot.open(tpath) as f:
                if "h_EventCount" not in f:
                    raise ValueError(f"Missing h_EventCount generated denominator in {tpath}")
                n_gen = float(np.sum(f["h_EventCount"].values(flow=False)))
                tree = f["UpsilonTree"]
                if not np.isclose(n_gen, float(tree.num_entries), rtol=0.0, atol=1e-6):
                    raise ValueError(f"h_EventCount ({n_gen}) != tree entries ({tree.num_entries}) in {tpath}")
                sig_n_gen[energy][state] = n_gen
                sig_cache[energy][state] = tree.arrays(branches, library="np")

    y_fine_edges = [-1.2, 0.0, 0.4, 0.8, 1.1, 1.4, 2.4]
    y_coarse_edges = [-1.2, 0.0, 0.8, 1.4, 2.4]

    for mode_key, apply_fid in (("unfiltered", False), ("fiducial", True)):
        sig_mode: dict[str, Any] = {}
        for energy in ENERGIES:
            w_max = 70.0 if energy == "9x130" else 100.0
            sig_mode[energy] = {}
            for state in STATES:
                spec = SIGNAL_SPECS[state]
                m0 = {"1S": 9.46030, "2S": 10.02326, "3S": 10.35520}[state]
                arr = sig_cache[energy][state]
                sel = (
                    np.isfinite(arr["true_mass"])
                    & (np.abs(arr["true_mass"] - m0) <= 0.2)
                    & (arr["true_Q2"] >= 0.0)
                    & (arr["true_Q2"] <= float(spec["q2_cut"]))
                    & (arr["true_W"] >= 20.0)
                    & (arr["true_W"] <= w_max)
                    & (arr["reco_mass"] >= 8.0)
                    & (arr["reco_mass"] <= 12.0)
                    & (arr["reco_W"] >= 20.0)
                    & (arr["reco_W"] <= w_max)
                    & (np.abs(arr["sigma_epz"] - 18.0) <= 1.8)
                    & np.isin(arr["reco_topology"], (1, 2))
                    & np.isfinite(arr["reco_tagged_proton_p"])
                    & (arr["reco_tagged_proton_p"] > 0.0)
                )
                if apply_fid:
                    sel &= daughter_fiducial_mask(
                        arr["reco_ePlus_pT"],
                        arr["reco_ePlus_eta"],
                        arr["reco_decay_eMinus_pT"],
                        arr["reco_decay_eMinus_eta"],
                    )
                prob, occ = _half_plane_pair_survival_prob(
                    arr["reco_ePlus_eta"][sel],
                    arr["reco_decay_eMinus_eta"][sel],
                    arr["reco_ePlus_pT"][sel],
                    arr["reco_decay_eMinus_pT"][sel],
                    arr["reco_pT"][sel],
                )
                ret = float(np.mean(prob)) if len(prob) else 0.0
                sig_mode[energy][state] = {
                    "n_generated_h_EventCount": int(round(sig_n_gen[energy][state])),
                    "nominal_selected_mc": int(sel.sum()),
                    "half_plane_retention_vs_nominal": ret,
                    "half_plane_loss_percent": 100.0 * (1.0 - ret),
                    **occ,
                }
        out["signal_proton_tagged"][mode_key] = sig_mode

        bh_mode: dict[str, Any] = {}
        ps_mode: dict[str, Any] = {}
        for energy, setting, lumi_tag in (
            ("9x275", "9x275-hiacc", 2.5),
            ("9x130", "9x130", 1.0),
        ):
            bh_mode[energy] = {}
            ps_mode[energy] = {}
            w_max = 70.0 if energy == "9x130" else 100.0
            arr_1s = sig_cache[energy]["1S"]
            spec_1s = SIGNAL_SPECS["1S"]
            truth_1s = (
                np.isfinite(arr_1s["true_mass"])
                & (np.abs(arr_1s["true_mass"] - 9.46030) <= 0.2)
                & (arr_1s["true_Q2"] >= 0.0)
                & (arr_1s["true_Q2"] <= float(spec_1s["q2_cut"]))
                & (arr_1s["true_W"] >= 20.0)
                & (arr_1s["true_W"] <= w_max)
            )
            n_generated_1s = sig_n_gen[energy]["1S"]

            for sel_mode, sel_short, lumi in (
                ("proton-tagged", "tagged", lumi_tag),
                ("inclusive", "inclusive", 10.0),
            ):
                tot_nom = 0.0
                tot_half = 0.0
                w_n0 = 0.0
                w_n1 = 0.0
                w_n2 = 0.0

                bh_w_list = []
                bh_y_list = []
                bh_W_list = []
                bh_pt2_list = []
                bh_mass_list = []
                bh_ro_list = []
                bh_hp_list = []
                bh_ri_list = []

                for h in ("hminus", "hplus"):
                    xsec_pb = float(benchmark["samples"][energy][h]["cross_section_pb"])
                    scale_lumi_fb = 0.5 * (xsec_pb * 1000.0) * lumi
                    d = bh_cache[setting][h]
                    ep_pt = d["reco_ePlus_pT"]
                    ep_eta = d["reco_ePlus_eta"]
                    em_pt = d["reco_decay_eMinus_pT"]
                    em_eta = d["reco_decay_eMinus_eta"]
                    pair_pt = d["reco_pT"]
                    fw = d["foam_weight"]
                    gen_sumw = float(d["generated_sumw"].sum())
                    bins = selection_bins(
                        d["reco_mass"],
                        d["reco_W"],
                        d["sigma_epz"],
                        d["tagged"].astype(bool),
                        setting,
                        sel_mode,
                    )
                    sel = bins >= 0
                    if apply_fid:
                        sel &= daughter_fiducial_mask(ep_pt, ep_eta, em_pt, em_eta)
                    ev_w = fw[sel] * (scale_lumi_fb / gen_sumw)
                    prob, _ = _half_plane_pair_survival_prob(
                        ep_eta[sel], em_eta[sel], ep_pt[sel], em_pt[sel], pair_pt[sel]
                    )
                    ro_m = femc_acceptance_mask(ep_eta[sel], em_eta[sel], "remove_outer").astype(float)
                    ri_m = femc_acceptance_mask(ep_eta[sel], em_eta[sel], "remove_inner").astype(float)
                    in_p = ep_eta[sel] >= FEMC_BARREL_ENDCAP_TRACK_ETA
                    in_m = em_eta[sel] >= FEMC_BARREL_ENDCAP_TRACK_ETA
                    tot_nom += float(ev_w.sum())
                    tot_half += float(np.dot(ev_w, prob))
                    w_n0 += float(ev_w[(~in_p) & (~in_m)].sum())
                    w_n1 += float(ev_w[in_p ^ in_m].sum())
                    w_n2 += float(ev_w[in_p & in_m].sum())

                    bh_w_list.append(ev_w)
                    bh_y_list.append(d["reco_y"][sel])
                    bh_W_list.append(d["reco_W"][sel])
                    bh_pt2_list.append(pair_pt[sel] ** 2)
                    bh_mass_list.append(d["reco_mass"][sel])
                    bh_ro_list.append(ro_m)
                    bh_hp_list.append(prob)
                    bh_ri_list.append(ri_m)

                ret_bh = tot_half / tot_nom if tot_nom > 0 else 0.0
                bh_mode[energy][sel_short] = {
                    "luminosity_invfb": lumi,
                    "nominal_bh_8_12_GeV": tot_nom,
                    "half_plane_bh_8_12_GeV": tot_half,
                    "half_plane_retention_vs_nominal": ret_bh,
                    "half_plane_loss_percent": 100.0 * (1.0 - ret_bh),
                    "weighted_frac_0_in_femc": w_n0 / tot_nom if tot_nom > 0 else 0.0,
                    "weighted_frac_1_in_femc": w_n1 / tot_nom if tot_nom > 0 else 0.0,
                    "weighted_frac_2_in_femc": w_n2 / tot_nom if tot_nom > 0 else 0.0,
                }

                # Build differential selectivity profile inside 1S +-2 sigma peak window (|m - 9.4603| <= 0.105 GeV)
                lumi_eval = 10.0 if (energy == "9x130" and sel_short == "tagged") else lumi
                lumi_ratio = lumi_eval / lumi
                bh_w_all = np.concatenate(bh_w_list) * lumi_ratio
                bh_y_all = np.concatenate(bh_y_list)
                bh_W_all = np.concatenate(bh_W_list)
                bh_pt2_all = np.concatenate(bh_pt2_list)
                bh_m_all = np.concatenate(bh_mass_list)
                bh_facs = {
                    "remove_outer": np.concatenate(bh_ro_list),
                    "half_plane": np.concatenate(bh_hp_list),
                    "remove_inner": np.concatenate(bh_ri_list),
                }
                bh_in_peak = np.abs(bh_m_all - 9.46030) <= 0.105

                if sel_mode == "proton-tagged":
                    topo_sel = (
                        np.isin(arr_1s["reco_topology"], (1, 2))
                        & np.isfinite(arr_1s["reco_tagged_proton_p"])
                        & (arr_1s["reco_tagged_proton_p"] > 0.0)
                    )
                else:
                    # Inclusive selection includes topologies 1-2 (proton found) and 3-4 (no proton found)
                    topo_sel = np.isin(arr_1s["reco_topology"], (1, 2, 3, 4))

                sig_sel = (
                    truth_1s
                    & (arr_1s["reco_mass"] >= 8.0)
                    & (arr_1s["reco_mass"] <= 12.0)
                    & (arr_1s["reco_W"] >= 20.0)
                    & (arr_1s["reco_W"] <= w_max)
                    & (np.abs(arr_1s["sigma_epz"] - 18.0) <= 1.8)
                    & topo_sel
                )
                if apply_fid:
                    sig_sel &= daughter_fiducial_mask(
                        arr_1s["reco_ePlus_pT"],
                        arr_1s["reco_ePlus_eta"],
                        arr_1s["reco_decay_eMinus_pT"],
                        arr_1s["reco_decay_eMinus_eta"],
                    )
                sig_scale = float(spec_1s["visible_xsec_fb"][energy]) * lumi_eval / n_generated_1s
                sig_w_all = np.full(int(sig_sel.sum()), sig_scale, dtype=float)
                sig_y_all = arr_1s["reco_y"][sig_sel]
                sig_W_all = arr_1s["reco_W"][sig_sel]
                sig_pt2_all = arr_1s["reco_pT"][sig_sel] ** 2
                sig_m_all = arr_1s["reco_mass"][sig_sel]
                sig_hp_prob, _ = _half_plane_pair_survival_prob(
                    arr_1s["reco_ePlus_eta"][sig_sel],
                    arr_1s["reco_decay_eMinus_eta"][sig_sel],
                    arr_1s["reco_ePlus_pT"][sig_sel],
                    arr_1s["reco_decay_eMinus_pT"][sig_sel],
                    arr_1s["reco_pT"][sig_sel],
                )
                sig_facs = {
                    "remove_outer": femc_acceptance_mask(
                        arr_1s["reco_ePlus_eta"][sig_sel], arr_1s["reco_decay_eMinus_eta"][sig_sel], "remove_outer"
                    ).astype(float),
                    "half_plane": sig_hp_prob,
                    "remove_inner": femc_acceptance_mask(
                        arr_1s["reco_ePlus_eta"][sig_sel], arr_1s["reco_decay_eMinus_eta"][sig_sel], "remove_inner"
                    ).astype(float),
                }
                sig_in_peak = np.abs(sig_m_all - 9.46030) <= 0.105

                def _eval_slice(s_mask: np.ndarray, b_mask: np.ndarray, label_str: str) -> dict[str, Any]:
                    sm = sig_in_peak & s_mask
                    bm = bh_in_peak & b_mask
                    s0 = float(sig_w_all[sm].sum())
                    b0 = float(bh_w_all[bm].sum())
                    z0 = s0 / math.sqrt(max(s0 + b0, 1e-12))
                    p0 = 100.0 * s0 / max(s0 + b0, 1e-12)
                    sc_out: dict[str, Any] = {}
                    for sc in DESCOPED_SCENARIOS:
                        s1 = float((sig_w_all[sm] * sig_facs[sc][sm]).sum())
                        b1 = float((bh_w_all[bm] * bh_facs[sc][bm]).sum())
                        rs = s1 / s0 if s0 > 0 else 0.0
                        rb = b1 / b0 if b0 > 0 else 0.0
                        r_bs = rb / rs if rs > 1e-9 else None
                        z1 = s1 / math.sqrt(max(s1 + b1, 1e-12))
                        p1 = 100.0 * s1 / max(s1 + b1, 1e-12)
                        leff_ret = (z1 / z0) ** 2 if z0 > 0 else 0.0
                        leff_loss = 100.0 * (1.0 - leff_ret)
                        sig_loss = 100.0 * (1.0 - rs)
                        sc_out[sc] = {
                            "signal_yield": s1,
                            "bh_yield": b1,
                            "signal_retention": rs,
                            "bh_retention": rb,
                            "signal_loss_percent": sig_loss,
                            "bh_loss_percent": 100.0 * (1.0 - rb),
                            "selectivity_R_B_over_S": r_bs,
                            "favors_background": bool(r_bs is not None and r_bs > 1.0 + 1e-6),
                            "purity_percent": p1,
                            "purity_shift_pp": p1 - p0,
                            "significance_S_over_sqrt_S_plus_B": z1,
                            "significance_retention": z1 / z0 if z0 > 0 else 0.0,
                            "effective_lumi_retention": leff_ret,
                            "effective_lumi_loss_percent": leff_loss,
                            "excess_lumi_loss_over_signal_loss_pp": leff_loss - sig_loss,
                        }
                    return {
                        "region": label_str,
                        "nominal_signal": s0,
                        "nominal_bh": b0,
                        "nominal_purity_percent": p0,
                        "nominal_significance": z0,
                        "scenarios": sc_out,
                    }

                integrated_peak = _eval_slice(
                    np.ones(len(sig_w_all), dtype=bool),
                    np.ones(len(bh_w_all), dtype=bool),
                    "Integrated |m_ee - 9.4603| <= 0.105 GeV",
                )

                y_fine_bins = []
                for iy in range(len(y_fine_edges) - 1):
                    ylo, yhi = y_fine_edges[iy], y_fine_edges[iy + 1]
                    rec = _eval_slice(
                        (sig_y_all >= ylo) & (sig_y_all < yhi),
                        (bh_y_all >= ylo) & (bh_y_all < yhi),
                        f"y in [{ylo:.1f}, {yhi:.1f})",
                    )
                    rec["y_low"] = ylo
                    rec["y_high"] = yhi
                    rec["y_center"] = 0.5 * (ylo + yhi)
                    y_fine_bins.append(rec)

                y_coarse_bins = []
                for iy in range(len(y_coarse_edges) - 1):
                    ylo, yhi = y_coarse_edges[iy], y_coarse_edges[iy + 1]
                    rec = _eval_slice(
                        (sig_y_all >= ylo) & (sig_y_all < yhi),
                        (bh_y_all >= ylo) & (bh_y_all < yhi),
                        f"y in [{ylo:.1f}, {yhi:.1f})",
                    )
                    rec["y_low"] = ylo
                    rec["y_high"] = yhi
                    y_coarse_bins.append(rec)

                w_slices = [
                    _eval_slice(
                        (sig_W_all >= 20.0) & (sig_W_all < 45.0),
                        (bh_W_all >= 20.0) & (bh_W_all < 45.0),
                        "W in [20, 45) GeV (near-threshold / high-x_V)",
                    ),
                    _eval_slice(
                        sig_W_all >= 45.0,
                        bh_W_all >= 45.0,
                        f"W in [45, {w_max:.0f}] GeV (low-x_V)",
                    ),
                ]
                pt2_slices = [
                    _eval_slice(
                        sig_pt2_all < 0.2,
                        bh_pt2_all < 0.2,
                        "pT^2 < 0.2 GeV^2 (coherent peak)",
                    ),
                    _eval_slice(
                        (sig_pt2_all >= 0.2) & (sig_pt2_all < 1.0),
                        (bh_pt2_all >= 0.2) & (bh_pt2_all < 1.0),
                        "pT^2 in [0.2, 1.0) GeV^2 (slope lever arm)",
                    ),
                ]
                ps_mode[energy][sel_short] = {
                    "luminosity_invfb": lumi_eval,
                    "n_generated_1S_h_EventCount": int(round(n_generated_1s)),
                    "signal_topologies_included": [1, 2] if sel_mode == "proton-tagged" else [1, 2, 3, 4],
                    "mass_window": "|m_ee - 9.4603| <= 0.105 GeV (~+-2sigma)",
                    "integrated_peak": integrated_peak,
                    "y_fine_profile": y_fine_bins,
                    "y_coarse_profile": y_coarse_bins,
                    "w_profile": w_slices,
                    "pt2_profile": pt2_slices,
                }
        out["bh_continuum_8_12_GeV"][mode_key] = bh_mode
        out["phase_space_1S_pm2sigma_profiles"][mode_key] = ps_mode
    return out


def _run_primary_differential_subset(
    variant_dir: Path,
    results_dir: Path,
    work_dir: Path,
    *,
    n_toys: int = 400,
    workers: int = 2,
) -> dict[str, Any]:
    """Run primary proton-tagged Signal+BH differential unfolding configs for an fEMC variant."""
    benchmark = json.loads(BENCHMARK_PATH.read_text())
    cfg_275 = json.loads(REOPT_9X275_CFG.read_text())
    cfg_130 = json.loads(REOPT_9X130_CFG.read_text())
    tag_runs = variant_dir / "workspaces/tagged/results/generated/runs"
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
    cand_dir = variant_dir / "bh_candidates"
    bh_npz = {
        "9x130": {
            "hminus": cand_dir / "9x130_hminus.npz",
            "hplus": cand_dir / "9x130_hplus.npz",
        },
        "9x275": {
            "hminus": cand_dir / "9x275-hiacc_hminus.npz",
            "hplus": cand_dir / "9x275-hiacc_hplus.npz",
        },
    }
    specs = [
        ("9x275_L2p5_win2sig_bh1p0", "9x275", cfg_275, 2.5, 2.0, 1.0, n_toys, ("pt2", "y")),
        ("9x275_L2p5_win3sig_bh1p0", "9x275", cfg_275, 2.5, 3.0, 1.0, n_toys, ("pt2",)),
        ("9x130_L1_win2sig_bh1p0", "9x130", cfg_130, 1.0, 2.0, 1.0, n_toys, ("pt2",)),
        ("9x130_L10_win2sig_bh1p0", "9x130", cfg_130, 10.0, 2.0, 1.0, n_toys, ("pt2",)),
    ]
    cache_dir = work_dir / "diff_cache"
    tasks = [
        (
            rk,
            energy,
            bcfg,
            lumi,
            wsig,
            bh_sc,
            nt,
            obs,
            sig_roots[energy],
            bh_npz[energy],
            benchmark["samples"][energy],
            cache_dir / f"{rk}.json",
        )
        for rk, energy, bcfg, lumi, wsig, bh_sc, nt, obs in specs
    ]

    runs_out: dict[str, Any] = {}
    if workers > 1 and len(tasks) > 1:
        ctx = multiprocessing.get_context("spawn")
        with concurrent.futures.ProcessPoolExecutor(max_workers=workers, mp_context=ctx) as pool:
            futs = [pool.submit(_execute_one_diff_run, t) for t in tasks]
            for fut in concurrent.futures.as_completed(futs):
                rk, rec, dt, cached = fut.result()
                runs_out[rk] = rec
                b1 = rec["cases"]["1S"]["pt2"].get("physics_summary", {}).get("b_slope_GeVminus2")
                st1 = rec["cases"]["1S"]["pt2"].get("overall_status")
                print(f"    diff {rk} ({'cached' if cached else f'{dt:.1f}s'}): 1S status={st1}, b={b1}", flush=True)
    else:
        for t in tasks:
            rk, rec, dt, cached = _execute_one_diff_run(t)
            runs_out[rk] = rec

    ordered_runs = {sp[0]: runs_out[sp[0]] for sp in specs if sp[0] in runs_out}
    paper_diff_ref = json.loads(PAPER_DIFF_AUDIT.read_text())
    payload = {
        "slope_references": paper_diff_ref["slope_references"],
        "paper_signal_only_reference_slopes": paper_diff_ref["slope_fits"],
        "runs": ordered_runs,
    }
    results_dir.mkdir(parents=True, exist_ok=True)
    (results_dir / "differential_with_bh.json").write_text(
        json.dumps(payload, indent=2, allow_nan=False) + "\n"
    )
    return payload


def _extract_scenario_metrics(
    bh_summary: dict[str, Any],
    mass_data: dict[str, Any],
    diff_data: dict[str, Any] | None,
    *,
    nominal_mass_data: dict[str, Any] | None = None,
    toys_requested: bool = True,
) -> dict[str, Any]:
    """Extract clean comparison metrics across mass scenarios and differential runs."""
    ref_mass = nominal_mass_data if nominal_mass_data is not None else mass_data
    mass_table: dict[str, Any] = {}
    for skey, scen in mass_data.items():
        proj = bh_summary["projections"][skey]
        mfit = scen["signal_plus_bh"]["bh_1p0x"]["models"]["exp_quadratic"]
        ivs = mfit["intervals"]["states"]
        ref_ivs = ref_mass[skey]["signal_plus_bh"]["bh_1p0x"]["models"]["exp_quadratic"]["intervals"]["states"]
        sig_tots = scen["expected_signal_totals"]
        s_all = float(sum(sig_tots.values()))
        bh_tot = float(proj["bh_expected_total"])
        bh_err = float(proj["bh_template_mc_error_total"])

        states_rec = {}
        for s in STATES:
            fy = ivs[s]["fitted_yield"]
            sc = ivs[s]["fitted_sigma_core_MeV"]
            # Compare all fEMC geometries inside a fixed common nominal +-2 sigma_core window
            sig_m_common = float(ref_ivs[s]["fitted_sigma_core_MeV"]["value"]) / 1000.0
            m0 = {"1S": 9.46030, "2S": 10.02326, "3S": 10.35520}[s]
            edges = np.asarray(scen["edges_50MeV_GeV"], dtype=float)
            centers = 0.5 * (edges[:-1] + edges[1:])
            in_win = np.abs(centers - m0) <= 2.0 * sig_m_common
            win_idx = np.flatnonzero(in_win)
            win_bounds = (
                [float(edges[int(win_idx[0])]), float(edges[int(win_idx[-1]) + 1])]
                if len(win_idx)
                else [float(m0 - 2.0 * sig_m_common), float(m0 + 2.0 * sig_m_common)]
            )
            s_win = float(np.asarray(scen["expected_signal_50MeV"][s], dtype=float)[in_win].sum())
            b_win = float(np.asarray(mfit["expected_bh"], dtype=float)[in_win].sum())
            sb_sig = s_win / math.sqrt(max(s_win + b_win, 1e-12))
            purity_win = 100.0 * s_win / max(s_win + b_win, 1e-12)
            half_err = (
                0.5 * (float(fy["error_high"]) + float(fy["error_low"]))
                if (
                    fy.get("status") == "TWO_SIDED"
                    and fy.get("error_high") is not None
                    and fy.get("error_low") is not None
                )
                else None
            )
            rel_err = (
                half_err / float(fy["value"])
                if (half_err is not None and float(fy["value"]) > 0)
                else None
            )
            rel_err_vs_true = (
                half_err / float(sig_tots[s])
                if (half_err is not None and float(sig_tots[s]) > 0)
                else None
            )
            states_rec[s] = {
                "expected_signal": float(sig_tots[s]),
                "fitted_yield": fy,
                "fitted_yield_half_width_error": half_err,
                "fitted_yield_rel_stat_error": rel_err,
                "fitted_yield_rel_error_vs_true": rel_err_vs_true,
                "fitted_sigma_core_MeV": sc,
                "window_pm2sigma_common_GeV": win_bounds,
                "window_pm2sigma_common_n_bins": int(in_win.sum()),
                "window_pm2sigma_signal": s_win,
                "window_pm2sigma_bh": b_win,
                "window_pm2sigma_purity_percent": purity_win,
                "window_pm2sigma_S_over_sqrt_S_plus_B": sb_sig,
            }

        toys = scen["signal_plus_bh"]["bh_1p0x"].get("exp_quadratic_toys")
        if toys and "states" in toys:
            cov_by_state = {
                st: toys["states"][st].get("profile_coverage")
                for st in STATES
                if st in toys["states"]
            }
            cov_1s = cov_by_state.get("1S")
            toy_status = (
                "CONVERGED"
                if float(toys.get("failed_fraction", 0.0)) == 0.0
                else "PARTIAL_FAILURES"
            )
        else:
            cov_by_state = None
            cov_1s = None
            toy_status = "NOT_RUN_BY_DESIGN" if not toys_requested else "MISSING"

        mass_table[skey] = {
            "energy": scen["energy"],
            "selection": scen["selection"],
            "luminosity_invfb": scen["luminosity_invfb"],
            "expected_signal_sum_all_states": s_all,
            "expected_bh_8_12_GeV": bh_tot,
            "bh_mc_error_8_12_GeV": bh_err,
            "bh_mc_rel_error": bh_err / bh_tot if bh_tot > 0 else 0.0,
            "states": states_rec,
            "toy_status": toy_status,
            "toy_68pct_coverage_yield_1S": cov_1s,
            "toy_68pct_coverage_by_state": cov_by_state,
        }

    diff_table: dict[str, Any] = {}
    if diff_data and "runs" in diff_data:
        for rk, rdata in diff_data["runs"].items():
            c1 = rdata["cases"]["1S"]["pt2"]
            phys = c1.get("physics_summary", {})
            bkg = c1.get("background_summary", {})
            stress_by_fac = {
                round(float(item["bh_factor"]), 2): item.get("b_shift")
                for item in (c1.get("bh_normalization_stress") or [])
                if "bh_factor" in item
            }
            sel_edges = c1.get("selected_edges") or []
            diff_table[rk] = {
                "overall_status": c1.get("overall_status"),
                "n_bins": max(0, len(sel_edges) - 1),
                "selected_edges": sel_edges,
                "b_slope_GeVminus2": phys.get("b_slope_GeVminus2"),
                "b_err_low": phys.get("b_err_low"),
                "b_err_high": phys.get("b_err_high"),
                "amplitude_pb_per_GeV2": phys.get("amplitude_pb_per_GeV2"),
                "signal_reco_in_fit": (
                    bkg.get("signal_in_fit_total")
                    if bkg.get("signal_in_fit_total") is not None
                    else bkg.get("signal_reco_in_fit")
                ),
                "bh_reco_in_fit": (
                    bkg.get("bh_in_fit_total")
                    if bkg.get("bh_in_fit_total") is not None
                    else bkg.get("bh_reco_in_fit")
                ),
                "cross_state_reco_in_fit": (
                    bkg.get("cross_state_in_fit_total")
                    if bkg.get("cross_state_in_fit_total") is not None
                    else bkg.get("cross_state_reco_in_fit")
                ),
                "delta_b_bh_minus_5pct": stress_by_fac.get(0.95),
                "delta_b_bh_plus_5pct": stress_by_fac.get(1.05),
                "delta_b_bh_minus_10pct": stress_by_fac.get(0.90),
                "delta_b_bh_plus_10pct": stress_by_fac.get(1.10),
                "fit_bins_pb_per_GeV2": c1.get("slope_inference", {}).get("fit_bins_pb_per_GeV2", []),
            }

    return {"mass_scenarios": mass_table, "differential_1S_pt2": diff_table}


def build_working_point_selectivity_audit(
    fid_extracted: dict[str, dict[str, Any]],
    unf_extracted: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    """Compare BH-vs-signal retention selectivity R_{B/S} and effective performance loss across all working points."""
    out: dict[str, Any] = {
        "definitions": {
            "selectivity_R_B_over_S": (
                "R_{B/S} = (BH_descoped / BH_nominal) / (Signal_descoped / Signal_nominal) "
                "= (S/B)_nominal / (S/B)_descoped. R_{B/S} > 1 indicates descoping favors "
                "Bethe-Heitler background over Upsilon signal, degrading S/B purity on top of "
                "signal count loss."
            ),
            "effective_lumi_loss_percent": (
                "100 * [1 - (Z_descoped / Z_nominal)^2] where Z = S / sqrt(S + B) in the +-2sigma "
                "peak window; equals 100 * [1 - r_S * (1 + B_0/S_0) / (1 + R_{B/S} * B_0/S_0)]. "
                "Exceeds raw signal loss 100 * (1 - r_S) whenever R_{B/S} > 1."
            ),
            "mass_fit_effective_lumi_loss_percent": (
                "100 * [1 - (rel_err_nominal / rel_err_descoped)^2] where rel_err = "
                "0.5 * (sigma_+ + sigma_-) / N_true from the 68% profile-likelihood mass fit."
            ),
        },
        "modes": {},
    }

    for mode_key, block in (("fiducial", fid_extracted), ("unfiltered", unf_extracted)):
        mode_rec: dict[str, Any] = {}
        nom_ms = block["nominal"]["mass_scenarios"]
        for mkey, nrec in nom_ms.items():
            wp_rec: dict[str, Any] = {}
            bh0 = float(nrec["expected_bh_8_12_GeV"])
            for scen in DESCOPED_SCENARIOS:
                crec = block[scen]["mass_scenarios"][mkey]
                bh1 = float(crec["expected_bh_8_12_GeV"])
                rb_812 = bh1 / bh0 if bh0 > 0 else 0.0
                st_out: dict[str, Any] = {}
                for s in STATES:
                    sn = nrec["states"][s]
                    sc = crec["states"][s]
                    rs_tot = float(sc["expected_signal"]) / max(float(sn["expected_signal"]), 1e-12)
                    rs_win = float(sc["window_pm2sigma_signal"]) / max(float(sn["window_pm2sigma_signal"]), 1e-12)
                    rb_win = float(sc["window_pm2sigma_bh"]) / max(float(sn["window_pm2sigma_bh"]), 1e-12)
                    r_bs_812 = rb_812 / rs_tot if rs_tot > 0 else None
                    r_bs_win = rb_win / rs_win if rs_win > 0 else None
                    z0 = float(sn["window_pm2sigma_S_over_sqrt_S_plus_B"])
                    z1 = float(sc["window_pm2sigma_S_over_sqrt_S_plus_B"])
                    leff_loss = 100.0 * (1.0 - (z1 / z0) ** 2) if z0 > 0 else 0.0
                    sig_loss_tot = 100.0 * (1.0 - rs_tot)
                    sig_loss_win = 100.0 * (1.0 - rs_win)

                    re0 = sn.get("fitted_yield_rel_error_vs_true")
                    re1 = sc.get("fitted_yield_rel_error_vs_true")
                    fit_leff_loss = (
                        100.0 * (1.0 - (float(re0) / float(re1)) ** 2)
                        if (re0 is not None and re1 is not None and float(re1) > 0)
                        else None
                    )
                    st_out[s] = {
                        "signal_retention_8_12": rs_tot,
                        "signal_loss_percent_8_12": sig_loss_tot,
                        "bh_retention_8_12": rb_812,
                        "bh_loss_percent_8_12": 100.0 * (1.0 - rb_812),
                        "selectivity_R_B_over_S_8_12": r_bs_812,
                        "favors_background_8_12": bool(r_bs_812 is not None and r_bs_812 > 1.0 + 1e-6),
                        "window_pm2sigma_signal_retention": rs_win,
                        "window_pm2sigma_bh_retention": rb_win,
                        "selectivity_R_B_over_S_pm2sigma": r_bs_win,
                        "favors_background_pm2sigma": bool(r_bs_win is not None and r_bs_win > 1.0 + 1e-6),
                        "purity_pm2sigma_percent": sc["window_pm2sigma_purity_percent"],
                        "purity_pm2sigma_shift_pp": (
                            float(sc["window_pm2sigma_purity_percent"])
                            - float(sn["window_pm2sigma_purity_percent"])
                        ),
                        "significance_pm2sigma": z1,
                        "significance_loss_percent": 100.0 * (1.0 - z1 / z0) if z0 > 0 else 0.0,
                        "effective_lumi_loss_percent_pm2sigma": leff_loss,
                        "excess_lumi_loss_over_window_signal_loss_pp": leff_loss - sig_loss_win,
                        "fitted_yield_rel_error_vs_true_percent": (
                            None if re1 is None else 100.0 * float(re1)
                        ),
                        "mass_fit_effective_lumi_loss_percent": fit_leff_loss,
                    }
                wp_rec[scen] = st_out
            mode_rec[mkey] = wp_rec
        out["modes"][mode_key] = mode_rec
    return out


def render_femc_descoping_figure(
    *,
    fiducial_mass_by_scen: dict[str, dict[str, Any]],
    fiducial_diff_by_scen: dict[str, dict[str, Any]],
    xq2_summary: dict[str, Any],
    half_plane_audit: dict[str, Any],
    descoping_summary: dict[str, Any],
    output_path: Path,
) -> dict[str, Any]:
    """Render 6-panel publication summary keeping half-plane in all panels and showing R_{B/S} > 1."""
    set_style()
    fig, axes = plt.subplots(3, 2, figsize=(13.8, 14.2))
    fig.subplots_adjust(left=0.075, right=0.98, top=0.918, bottom=0.062, wspace=0.23, hspace=0.34)
    fig.suptitle(
        r"ePIC fEMC descoping impact on $\Upsilon(1\mathrm{S},2\mathrm{S},3\mathrm{S})\to e^{+}e^{-}$ with Bethe–Heitler continuum",
        fontsize=15.0,
        weight="bold",
        y=0.974,
    )
    fig.text(
        0.5,
        0.946,
        r"ECAL-rematched (EICrecon #3011) + 4M-event weighted BH continuum  ·  All four options: Nominal, Remove outer, Half-plane ($x>0$/$y<0$), Remove inner",
        ha="center",
        fontsize=10.6,
        color="#333333",
    )

    # ------------------------------------------------------------------
    # Panel (a): 9x275 GeV, 2.5 fb^-1 proton-tagged Signal+BH mass spectra & fits (all 4 options)
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    ymax_a = 0.0
    for scen, lw, alpha_st in (
        ("nominal", 1.85, 0.90),
        ("remove_outer", 1.70, 0.88),
        ("half_plane", 1.65, 0.88),
        ("remove_inner", 1.65, 0.88),
    ):
        c = _dense_mass_curves(
            fiducial_mass_by_scen[scen]["9x275_tagged_L2p5"], "bh_1p0x", "exp_quadratic"
        )
        col = SCENARIO_COLORS[scen]
        n1 = c["intervals"]["states"]["1S"]["fitted_yield"]
        lbl = (
            f"{SCENARIO_SHORT_LABELS[scen]}: "
            f"$N_{{1\\mathrm{{S}}}}={n1['value']:.1f}^{{+{n1['error_high']:.1f}}}_{{-{n1['error_low']:.1f}}}$"
        )
        ax.stairs(c["asimov"], c["edges"], color=col, lw=1.0, alpha=0.50)
        ax.plot(c["dense_x"], c["total_curve"], color=col, lw=lw, alpha=alpha_st, label=lbl)
        ax.plot(c["dense_x"], c["bkg_curve"], color=col, lw=1.05, ls="--", alpha=0.72)
        ymax_a = max(ymax_a, float(c["asimov"].max()), float(c["total_curve"].max()))
    ax.set_xlim(8.0, 12.0)
    ax.set_ylim(0.0, ymax_a * 1.48)
    ax.set_xlabel(r"Reconstructed $m_{e^{+}e^{-}}$ [GeV]", fontsize=11.6)
    ax.set_ylabel("Expected events / 0.05 GeV", fontsize=11.6)
    ax.set_title(r"(a) $9\times275$ GeV, $2.5$ fb$^{-1}$ tagged: 3-DSCB + BH continuum fits", fontsize=11.3)
    ax.legend(loc="upper right", frameon=False, fontsize=8.4, handlelength=1.45)

    # ------------------------------------------------------------------
    # Panel (b): Relative yield retention (%) across 1S, 2S, 3S, BH, and 1S L_eff = (Z/Z_0)^2
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    categories = [
        r"$\Upsilon(1\mathrm{S})$",
        r"$\Upsilon(2\mathrm{S})$",
        r"$\Upsilon(3\mathrm{S})$",
        "BH\n(8–12 GeV)",
        r"$1\mathrm{S}\ \pm 2\sigma$" "\n" r"$\mathcal{L}_{\mathrm{eff}}/\mathcal{L}$",
    ]
    x_pos = np.arange(len(categories), dtype=float)
    width = 0.245

    fid_comp = descoping_summary["fiducial"]["mass_scenarios"]
    nom_275 = fid_comp["nominal"]["9x275_tagged_L2p5"]
    z0_275 = float(nom_275["states"]["1S"]["window_pm2sigma_S_over_sqrt_S_plus_B"])

    def _bar_vals(sc_key: str) -> list[float]:
        rec = fid_comp[sc_key]["9x275_tagged_L2p5"]
        z1 = float(rec["states"]["1S"]["window_pm2sigma_S_over_sqrt_S_plus_B"])
        return (
            [
                100.0 * rec["states"][s]["expected_signal"] / nom_275["states"][s]["expected_signal"]
                for s in STATES
            ]
            + [100.0 * rec["expected_bh_8_12_GeV"] / nom_275["expected_bh_8_12_GeV"]]
            + [100.0 * (z1 / z0_275) ** 2]
        )

    ret_outer = _bar_vals("remove_outer")
    ret_half = _bar_vals("half_plane")
    ret_inner = _bar_vals("remove_inner")

    ax.axhline(100.0, color="#777777", ls=":", lw=1.0, zorder=1)
    bars_ro = ax.bar(
        x_pos - width,
        ret_outer,
        width=width,
        color=SCENARIO_COLORS["remove_outer"],
        alpha=0.88,
        label="Remove outer (favored)",
        zorder=3,
    )
    bars_hp = ax.bar(
        x_pos,
        ret_half,
        width=width,
        color=SCENARIO_COLORS["half_plane"],
        alpha=0.88,
        label="Half-plane ($x>0$ / $y<0$)",
        zorder=3,
    )
    bars_ri = ax.bar(
        x_pos + width,
        ret_inner,
        width=width,
        color=SCENARIO_COLORS["remove_inner"],
        alpha=0.88,
        label="Remove inner",
        zorder=3,
    )
    for bars in (bars_ro, bars_hp, bars_ri):
        for b in bars:
            h = b.get_height()
            ax.text(
                b.get_x() + 0.5 * b.get_width(),
                h + 1.3,
                f"{h:.0f}%",
                ha="center",
                va="bottom",
                fontsize=7.8,
                color="#222222",
            )
    ax.set_xticks(x_pos, categories, fontsize=10.0)
    ax.set_ylim(0.0, 126.0)
    ax.set_ylabel("Retention vs nominal fEMC [%]", fontsize=11.6)
    ax.set_title(r"(b) $9\times275$ GeV tagged: signal, BH & $\mathcal{L}_{\mathrm{eff}}=(Z/Z_{\mathrm{nom}})^2$ retention", fontsize=11.3)
    ax.legend(loc="upper right", frameon=False, fontsize=8.8, ncol=1)

    # ------------------------------------------------------------------
    # Panel (c): Official plot_femc_xq2 Upsilon(1S) relative loss vs truth x_V (all 3 descoped options)
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    for energy, ls_e, mks in (
        ("9x275", "-", {"remove_outer": "o", "half_plane": "D", "remove_inner": "s"}),
        ("9x130", "--", {"remove_outer": "^", "half_plane": "P", "remove_inner": "v"}),
    ):
        prof = xq2_summary["modes"]["fiducial"]["1S"][energy]["xv_marginal_loss_profile"]
        e_lbl = energy.replace("x", r"\times")
        for sc in DESCOPED_SCENARIOS:
            lkey = f"loss_percent_{sc}"
            valid = [r for r in prof if r.get(lkey) is not None and r["selected_mc_nominal"] >= 25]
            if valid:
                xc = [math.sqrt(r["xv_low"] * r["xv_high"]) for r in valid]
                yv = [r[lkey] for r in valid]
                ax.plot(
                    xc,
                    yv,
                    marker=mks[sc],
                    ls=ls_e,
                    lw=1.65,
                    ms=4.8,
                    color=SCENARIO_COLORS[sc],
                    label=rf"{SCENARIO_SHORT_LABELS[sc]} (${e_lbl}$)",
                )
    ax.set_xscale("log")
    ax.set_xlim(0.005, 1.0)
    ax.set_ylim(-2.0, 112.0)
    ax.axhline(0.0, color="#888888", lw=0.8)
    ax.set_xlabel(r"True $x_V = (Q^2 + M_{\Upsilon}^2)/(W^2 + Q^2 - m_p^2)$", fontsize=11.4)
    ax.set_ylabel(r"Selected $\Upsilon(1\mathrm{S})$ yield loss [%]", fontsize=11.6)
    ax.set_title(r"(c) $\Upsilon(1\mathrm{S})$ selected-yield loss vs $x_V$ ($Q^2$-integrated)", fontsize=11.3)
    ax.legend(loc="upper left", frameon=False, fontsize=7.9, ncol=1, handlelength=1.8)
    ax.text(
        0.57,
        0.24,
        r"Forward $y_{\Upsilon}>1.2$ (high $x_V$):"
        "\n"
        r"$\cdot$ Remove inner: $76$–$100\%$ loss"
        "\n"
        r"$\cdot$ Half-plane: $48$–$95\%$ loss"
        "\n"
        r"$\cdot$ Remove outer: $\leq 23\%$ loss",
        transform=ax.transAxes,
        fontsize=8.2,
        color="#222222",
        bbox={"boxstyle": "round,pad=0.25", "fc": "white", "ec": "#cccccc", "alpha": 0.93},
        zorder=6,
    )

    # ------------------------------------------------------------------
    # Panel (d): BH-to-Signal selectivity R_{B/S} = r_BH / r_S vs rapidity y_Upsilon
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    ps_fid = half_plane_audit["phase_space_1S_pm2sigma_profiles"]["fiducial"]["9x275"]["tagged"]["y_fine_profile"]
    ps_unf = half_plane_audit["phase_space_1S_pm2sigma_profiles"]["unfiltered"]["9x275"]["tagged"]["y_fine_profile"]

    ax.axhspan(1.0, 1.25, color="#fce8e6", alpha=0.65, zorder=0)
    ax.axhline(1.0, color="#b3261e", ls="--", lw=1.15, zorder=2)
    ax.text(
        -1.12,
        1.195,
        r"$\mathcal{R}_{B/S} > 1$: descoping favors BH over signal ($S/B$ degrades)",
        fontsize=8.4,
        weight="bold",
        color="#b3261e",
        va="top",
    )

    for sc, mk in (("remove_outer", "o"), ("half_plane", "D"), ("remove_inner", "s")):
        col = SCENARIO_COLORS[sc]
        pts_f = [
            (b["y_center"], b["scenarios"][sc]["selectivity_R_B_over_S"])
            for b in ps_fid
            if b["nominal_signal"] >= 1.0 and b["scenarios"][sc]["selectivity_R_B_over_S"] is not None
        ]
        pts_u = [
            (b["y_center"], b["scenarios"][sc]["selectivity_R_B_over_S"])
            for b in ps_unf
            if b["nominal_signal"] >= 1.0 and b["scenarios"][sc]["selectivity_R_B_over_S"] is not None
        ]
        if pts_f:
            ax.plot(
                [p[0] for p in pts_f],
                [p[1] for p in pts_f],
                marker=mk,
                ls="-",
                lw=1.75,
                ms=5.2,
                color=col,
                label=f"{SCENARIO_SHORT_LABELS[sc]} (fiducial)",
                zorder=4,
            )
        if pts_u:
            ax.plot(
                [p[0] for p in pts_u],
                [p[1] for p in pts_u],
                marker=mk,
                ls=":",
                lw=1.35,
                ms=4.6,
                mfc="white",
                mec=col,
                color=col,
                alpha=0.85,
                label=f"{SCENARIO_SHORT_LABELS[sc]} (unfiltered)",
                zorder=3,
            )
    ax.set_xlim(-1.2, 2.35)
    ax.set_ylim(0.10, 1.24)
    ax.set_xlabel(r"Reconstructed $\Upsilon(1\mathrm{S})$ rapidity $y_{\Upsilon}$", fontsize=11.6)
    ax.set_ylabel(r"Selectivity $\mathcal{R}_{B/S} = r_{\mathrm{BH}} / r_{S}$ ($\pm 2\sigma$)", fontsize=11.6)
    ax.set_title(r"(d) $9\times275$ GeV tagged: BH-to-signal retention selectivity vs $y_{\Upsilon}$", fontsize=11.3)
    ax.legend(loc="lower left", frameon=False, fontsize=7.9, ncol=1, handlelength=1.8)

    # ------------------------------------------------------------------
    # Panel (e): Effective luminosity loss 1 - (Z/Z_nom)^2 vs raw signal loss 1 - r_S across y_Upsilon
    # ------------------------------------------------------------------
    ax = axes[2, 0]
    for sc, mk in (("remove_outer", "o"), ("half_plane", "D"), ("remove_inner", "s")):
        col = SCENARIO_COLORS[sc]
        valid_b = [b for b in ps_fid if b["nominal_signal"] >= 1.0]
        yc = [b["y_center"] for b in valid_b]
        leff_l = [b["scenarios"][sc]["effective_lumi_loss_percent"] for b in valid_b]
        sig_l = [b["scenarios"][sc]["signal_loss_percent"] for b in valid_b]
        ax.plot(
            yc,
            leff_l,
            marker=mk,
            ls="-",
            lw=1.8,
            ms=5.2,
            color=col,
            label=rf"{SCENARIO_SHORT_LABELS[sc]}: $\Delta\mathcal{{L}}_{{\mathrm{{eff}}}}/\mathcal{{L}}$ (S+BH)",
            zorder=4,
        )
        ax.plot(
            yc,
            sig_l,
            ls="--",
            lw=1.15,
            color=col,
            alpha=0.65,
            zorder=3,
        )
    ax.axhline(0.0, color="#888888", lw=0.8)
    ax.set_xlim(-1.2, 2.35)
    ax.set_ylim(-3.0, 104.0)
    ax.set_xlabel(r"Reconstructed $\Upsilon(1\mathrm{S})$ rapidity $y_{\Upsilon}$", fontsize=11.6)
    ax.set_ylabel(r"Performance / yield loss vs nominal [%]", fontsize=11.6)
    ax.set_title(r"(e) $9\times275$ GeV tagged: $\Delta\mathcal{L}_{\mathrm{eff}}/\mathcal{L} = 1-(Z/Z_{\mathrm{nom}})^2$ (solid) vs $1-r_S$ (dashed)", fontsize=10.8)
    ax.legend(loc="upper left", frameon=False, fontsize=8.2)
    ax.text(
        0.04,
        0.56,
        r"At $y_{\Upsilon}\geq 0.8$, $\mathcal{R}_{B/S}>1$ pushes"
        "\n"
        r"Remove outer $\Delta\mathcal{L}_{\mathrm{eff}}/\mathcal{L}$ ($20$–$22\%$)"
        "\n"
        r"above raw signal loss ($15$–$18\%$);"
        "\n"
        r"Half-plane loses $27$–$59\%$ $\mathcal{L}_{\mathrm{eff}}$",
        transform=ax.transAxes,
        fontsize=8.1,
        color="#222222",
        bbox={"boxstyle": "round,pad=0.24", "fc": "white", "ec": "#cccccc", "alpha": 0.92},
        zorder=5,
    )

    # ------------------------------------------------------------------
    # Panel (f): Unfolded Upsilon(1S) dsigma_{gamma p}/dp_T^2 & slope b stability (all 4 options)
    # ------------------------------------------------------------------
    ax = axes[2, 1]
    all_rows_d = []
    for scen, mk, dx, ls_s in (
        ("nominal", "o", -0.015, "-"),
        ("remove_outer", "s", -0.005, "--"),
        ("half_plane", "D", 0.005, "-."),
        ("remove_inner", "^", 0.015, ":"),
    ):
        case = fiducial_diff_by_scen[scen]["runs"]["9x275_L2p5_win2sig_bh1p0"]["cases"]["1S"]["pt2"]
        fbins = case["slope_inference"]["fit_bins_pb_per_GeV2"]
        phys = case["physics_summary"]
        valid = [r for r in fbins if r["mean"] is not None and r["lower"] is not None and r["upper"] is not None]
        if not valid or phys.get("b_slope_GeVminus2") is None:
            continue
        all_rows_d.extend(valid)
        low = np.array([r["x_low"] for r in valid], dtype=float)
        high = np.array([r["x_high"] for r in valid], dtype=float)
        mean = np.array([r["mean"] for r in valid], dtype=float)
        lo = np.array([max(0.0, r["lower"]) for r in valid], dtype=float)
        hi = np.array([max(r["mean"], r["upper"]) for r in valid], dtype=float)
        b_v = float(phys["b_slope_GeVminus2"])
        b_el = float(phys["b_err_low"] or 0.0)
        b_eh = float(phys["b_err_high"] or 0.0)
        col = SCENARIO_COLORS[scen]
        lbl = rf"{SCENARIO_SHORT_LABELS[scen]}: $b={b_v:.2f}^{{+{b_eh:.2f}}}_{{-{b_el:.2f}}}$ GeV$^{{-2}}$"
        draw_intervals(
            ax,
            0.5 * (low + high) + dx,
            mean,
            lo,
            hi,
            fmt=mk,
            color=col,
            label=lbl,
            ms=4.6,
            capsize=2,
        )
        xg = np.linspace(0.0, 1.0, 200)
        ax.plot(xg, float(phys["amplitude_pb_per_GeV2"]) * np.exp(-b_v * xg), color=col, ls=ls_s, lw=1.3, alpha=0.85)

    ax.set_yscale("log")
    ax.set_xlim(0.0, 1.0)
    if all_rows_d:
        pos_m = [r["mean"] for r in all_rows_d if r["mean"] > 0]
        pos_l = [r["lower"] for r in all_rows_d if r["lower"] > 0]
        fl = min(min(pos_m) / 4.0, min(pos_l) / 1.5) if pos_l else min(pos_m) / 4.5
        mx = max(r["upper"] for r in all_rows_d)
        ax.set_ylim(fl, fl * (mx / fl) ** 1.55)
    ax.set_xlabel(r"$p_{T,\Upsilon(1\mathrm{S})}^{2}$ [GeV$^2$]", fontsize=11.6)
    ax.set_ylabel(r"$d\sigma_{\gamma p}/dp_{T}^{2}$ [pb/GeV$^2$]", fontsize=11.6)
    ax.set_title(r"(f) $9\times275$ GeV, $2.5$ fb$^{-1}$: unfolded $\Upsilon(1\mathrm{S})$ $p_T^2$ ($\pm 2\sigma$, S+BH)", fontsize=11.3)
    ax.legend(loc="upper right", frameon=False, fontsize=8.5)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=220, bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)
    return {"output": str(output_path)}


def _femc_yee_stages_fingerprint(vdir: Path, stages: tuple[str, ...], mass_toys: int) -> str | None:
    """Compute SHA-256 fingerprint over code, configs, BH templates/candidates, and workspace inputs."""
    code_files = [
        Path(__file__).resolve(),
        REPO / "analysis/scripts/background/run_full_yee_with_bh.py",
        REPO / "analysis/scripts/background/mass_fit_bh.py",
        REPO / "analysis/scripts/background/two_energy_bh.py",
        REPO / "analysis/scripts/background/project_bh.py",
        REPO / "analysis/scripts/background/w_bh.py",
        REPO / "analysis/scripts/background/verify_bh_qed_benchmark.py",
        BENCHMARK_PATH,
    ]
    if QED_VALIDATION_PATH.is_file():
        code_files.append(QED_VALIDATION_PATH)
    code_hashes: dict[str, str] = {}
    for p in code_files:
        if not p.is_file():
            return None
        try:
            rel = str(p.resolve().relative_to(REPO.resolve()))
        except ValueError:
            rel = p.name
        code_hashes[rel] = _sha256(p)

    tpl_dir = vdir / "bh_templates"
    cand_dir = vdir / "bh_candidates"
    ws_dir = vdir / "workspaces"
    if not (tpl_dir.is_dir() and cand_dir.is_dir() and ws_dir.is_dir()):
        return None
    tpl_hashes = {p.name: _sha256(p) for p in sorted(tpl_dir.glob("*.json"))}
    cand_hashes = {p.name: _sha256(p) for p in sorted(cand_dir.glob("*.npz"))}
    ws_hashes: dict[str, str] = {}
    for pat in ("**/mass_bins.csv", "**/mass_fit.json", "**/*_normalized.root"):
        for p in sorted(ws_dir.glob(pat)):
            if p.is_file():
                ws_hashes[str(p.relative_to(ws_dir))] = _sha256(p)
    if not tpl_hashes or not cand_hashes or not ws_hashes:
        return None
    manifest = {
        "schema_version": 2,
        "stages": list(stages),
        "mass_toys": int(mass_toys),
        "code_sha256": code_hashes,
        "bh_templates_sha256": tpl_hashes,
        "bh_candidates_sha256": cand_hashes,
        "workspace_inputs_sha256": ws_hashes,
    }
    blob = json.dumps(manifest, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")
    return hashlib.sha256(blob).hexdigest()


def _femc_yee_cache_valid(
    vdir: Path,
    rdir: Path,
    stages: tuple[str, ...],
    mass_toys: int,
    *,
    required_outputs: tuple[str, ...],
) -> tuple[bool, str | None]:
    fp = _femc_yee_stages_fingerprint(vdir, stages, mass_toys)
    if fp is None:
        return False, None
    if not all((rdir / name).is_file() for name in required_outputs):
        return False, fp
    meta_p = rdir / ".yee_stages_fingerprint.json"
    if not meta_p.is_file():
        return False, fp
    try:
        saved = json.loads(meta_p.read_text())
    except Exception:
        return False, fp
    return bool(saved.get("fingerprint") == fp), fp


def _write_femc_yee_cache_fingerprint(
    rdir: Path, fp: str | None, stages: tuple[str, ...], mass_toys: int
) -> None:
    if fp is None:
        return
    rdir.mkdir(parents=True, exist_ok=True)
    (rdir / ".yee_stages_fingerprint.json").write_text(
        json.dumps(
            {
                "fingerprint": fp,
                "stages": list(stages),
                "mass_toys": int(mass_toys),
            },
            indent=2,
            allow_nan=False,
        )
        + "\n"
    )


def run_femc_study(
    *,
    offline_dir: Path,
    rematched_inputs: Path,
    bh_full_candidates_dir: Path,
    fiducial_nominal_results_dir: Path,
    unfiltered_nominal_results_dir: Path,
    results_dir: Path,
    plots_dir: Path,
    mass_toys: int = 400,
    diff_toys: int = 400,
    workers: int = 2,
    force_recompute: bool = False,
) -> dict[str, Any]:
    t0 = time.time()
    results_dir.mkdir(parents=True, exist_ok=True)

    print("[1/5] Running official 2D (x_B, Q^2) and (x_V, Q^2) fEMC loss audits (all 4 scenarios)...", flush=True)
    xq2_summary = run_official_femc_xq2_audits(offline_dir, results_dir)

    print("[2/5] Computing exact azimuthal-isotropy half-plane & phase-space selectivity profiles...", flush=True)
    half_plane_audit = compute_half_plane_geometry_audit(rematched_inputs, bh_full_candidates_dir)

    print("[3/5] Running Signal + BH mass fits, two-energy, and differential unfolding across all 4 fEMC scenarios...", flush=True)
    fiducial_mass_by_scen: dict[str, dict[str, Any]] = {}
    fiducial_bh_by_scen: dict[str, dict[str, Any]] = {}
    fiducial_diff_by_scen: dict[str, dict[str, Any]] = {}

    fiducial_bh_by_scen["nominal"] = json.loads(
        (fiducial_nominal_results_dir / "bh_continuum_summary.json").read_text()
    )
    fiducial_mass_by_scen["nominal"] = json.loads(
        (fiducial_nominal_results_dir / "mass_fits_with_bh.json").read_text()
    )
    fiducial_diff_by_scen["nominal"] = json.loads(
        (fiducial_nominal_results_dir / "differential_with_bh.json").read_text()
    )

    for scen in DESCOPED_SCENARIOS:
        vkey = variant_key(True, scen)
        vdir = offline_dir / vkey
        rdir = vdir / "yee_results"
        wdir = vdir / "yee_work"
        fid_stages = ("projections", "mass", "two-energy")
        cache_ok, fp_fid = _femc_yee_cache_valid(
            vdir,
            rdir,
            fid_stages,
            mass_toys,
            required_outputs=(
                "bh_continuum_summary.json",
                "mass_fits_with_bh.json",
                "two_energy_inclusive_bh.json",
            ),
        )
        if force_recompute or not cache_ok:
            print(f"  - Running fiducial Signal+BH mass & two-energy for {vkey}...", flush=True)
            run_yee_stages(
                tagged_ws=vdir / "workspaces/tagged",
                inclusive_ws=vdir / "workspaces/inclusive",
                bh_templates_dir=vdir / "bh_templates",
                bh_candidates_dir=vdir / "bh_candidates",
                results_dir=rdir,
                work_out_dir=wdir,
                mass_toys=mass_toys,
                stages=fid_stages,
                allow_modified_signal=True,
            )
            _write_femc_yee_cache_fingerprint(rdir, fp_fid, fid_stages, mass_toys)
        print(f"  - Running fiducial Signal+BH primary differential runs for {vkey}...", flush=True)
        diff_payload = _run_primary_differential_subset(
            vdir, rdir, wdir, n_toys=diff_toys, workers=workers
        )
        fiducial_bh_by_scen[scen] = json.loads((rdir / "bh_continuum_summary.json").read_text())
        fiducial_mass_by_scen[scen] = json.loads((rdir / "mass_fits_with_bh.json").read_text())
        fiducial_diff_by_scen[scen] = diff_payload

    # Evaluate unfiltered Signal+BH mass fits across nominal / remove_outer / half_plane / remove_inner
    unfiltered_bh_by_scen: dict[str, dict[str, Any]] = {
        "nominal": json.loads(
            (unfiltered_nominal_results_dir / "bh_continuum_summary.json").read_text()
        )
    }
    unfiltered_mass_by_scen: dict[str, dict[str, Any]] = {
        "nominal": json.loads(
            (unfiltered_nominal_results_dir / "mass_fits_with_bh.json").read_text()
        )
    }
    unfiltered_diff_nom = json.loads(
        (unfiltered_nominal_results_dir / "differential_with_bh.json").read_text()
    )
    for scen in DESCOPED_SCENARIOS:
        vkey = variant_key(False, scen)
        vdir = offline_dir / vkey
        rdir = vdir / "yee_results"
        wdir = vdir / "yee_work"
        unf_stages = ("projections", "mass")
        cache_ok_u, fp_unf = _femc_yee_cache_valid(
            vdir,
            rdir,
            unf_stages,
            0,
            required_outputs=(
                "bh_continuum_summary.json",
                "mass_fits_with_bh.json",
            ),
        )
        if force_recompute or not cache_ok_u:
            print(f"  - Running unfiltered Signal+BH mass fits for {vkey}...", flush=True)
            run_yee_stages(
                tagged_ws=vdir / "workspaces/tagged",
                inclusive_ws=vdir / "workspaces/inclusive",
                bh_templates_dir=vdir / "bh_templates",
                bh_candidates_dir=vdir / "bh_candidates",
                results_dir=rdir,
                work_out_dir=wdir,
                mass_toys=0,
                stages=unf_stages,
                allow_modified_signal=True,
            )
            _write_femc_yee_cache_fingerprint(rdir, fp_unf, unf_stages, 0)
        unfiltered_bh_by_scen[scen] = json.loads((rdir / "bh_continuum_summary.json").read_text())
        unfiltered_mass_by_scen[scen] = json.loads((rdir / "mass_fits_with_bh.json").read_text())

    print("[4/5] Building BH-vs-signal selectivity & effective performance-loss audit...", flush=True)
    fid_extracted = {
        scen: _extract_scenario_metrics(
            fiducial_bh_by_scen[scen],
            fiducial_mass_by_scen[scen],
            fiducial_diff_by_scen[scen],
            nominal_mass_data=fiducial_mass_by_scen["nominal"],
            toys_requested=(mass_toys > 0),
        )
        for scen in FEMC_SCENARIOS
    }
    unf_extracted = {
        scen: _extract_scenario_metrics(
            unfiltered_bh_by_scen[scen],
            unfiltered_mass_by_scen[scen],
            unfiltered_diff_nom if scen == "nominal" else None,
            nominal_mass_data=unfiltered_mass_by_scen["nominal"],
            toys_requested=(scen == "nominal"),
        )
        for scen in FEMC_SCENARIOS
    }
    wp_selectivity = build_working_point_selectivity_audit(fid_extracted, unf_extracted)

    descoping_summary = {
        "study_metadata": {
            "ecal_matching": "EICrecon #3011 rematched track-to-cluster projections",
            "bh_continuum": "4,000-file (4,000,000-event) EpIC v1.1.8 weighted Bethe–Heitler",
            "scenarios_evaluated": list(FEMC_SCENARIOS),
            "offline_fiducial_cut": {
                "min_daughter_pt_GeV": MIN_DAUGHTER_PT_GEV,
                "max_abs_deta_ee": MAX_ABS_DETA_EE,
            },
            "femc_split_geometry": {
                "cluster_eta_split": FEMC_SPLIT_CLUSTER_ETA,
                "track_eta_split": FEMC_SPLIT_TRACK_ETA,
                "barrel_endcap_track_eta": FEMC_BARREL_ENDCAP_TRACK_ETA,
                "remove_outer_masked_region": "1.375 <= eta_track < 1.671 (cluster eta < 1.68)",
                "half_plane_masked_region": "180-deg half-plane in fEMC (keep_xpos x>0 or keep_yneg y<0, eta_track >= 1.375)",
                "remove_inner_masked_region": "eta_track >= 1.671 (cluster eta >= 1.68)",
            },
            "physics_recommendation": (
                "Remove outer (masking outer fEMC 1.38 <= eta_cl < 1.68 while preserving inner "
                "high-|eta| fEMC eta_cl >= 1.68) is strongly favored over both Half-plane (x>0/y<0) "
                "and Remove inner, while selectivity analysis reveals explicit regimes where descoping "
                "favors BH background over signal (R_{B/S} > 1): without offline daughter-fiducial "
                "cuts, Remove outer has R_{B/S} = 1.05–1.08 across all working points (inflating "
                "effective luminosity loss to 13%–17% vs 9%–11% signal loss); even with offline "
                "daughter-fiducial cuts, forward rapidity y_Upsilon >= 0.8 at both energies and "
                "9x275 near-threshold 20 <= W_gp < 45 GeV exhibit R_{B/S} = 1.07–1.09 under Remove "
                "outer (18.9%–21.9% effective luminosity loss, whereas 9x130 20 <= W_gp < 45 GeV "
                "remains milder at 13.9% tagged / 13.2% inclusive) and R_{B/S} = 1.00–1.04 at "
                "y_Upsilon >= 1.4 under Half-plane (55%–59% effective luminosity loss), whereas "
                "Remove inner wipes out 76%–100% of forward high-x_V signal and fails 9x275 +-3sigma "
                "p_T^2 slope validation."
            ),
        },
        "fiducial": {
            "mass_scenarios": {s: fid_extracted[s]["mass_scenarios"] for s in FEMC_SCENARIOS},
            "differential_1S_pt2": {s: fid_extracted[s]["differential_1S_pt2"] for s in FEMC_SCENARIOS},
        },
        "unfiltered": {
            "mass_scenarios": {s: unf_extracted[s]["mass_scenarios"] for s in FEMC_SCENARIOS},
            "nominal_differential_1S_pt2": unf_extracted["nominal"]["differential_1S_pt2"],
        },
        "selectivity_and_performance_loss": wp_selectivity,
        "half_plane_geometry_audit": half_plane_audit,
    }

    descoping_summary = plot_femc_xq2.clean_json(descoping_summary)
    out_json = results_dir / "femc_descoping_with_bh.json"
    out_json.write_text(json.dumps(descoping_summary, indent=2, allow_nan=False) + "\n")

    # Write flat summary CSV across all 4 scenarios including R_{B/S} and effective luminosity loss
    csv_rows: list[dict[str, Any]] = []
    for mode_key, block in (("fiducial", fid_extracted), ("unfiltered", unf_extracted)):
        for scen in FEMC_SCENARIOS:
            nom_ms = block["nominal"]["mass_scenarios"]
            cur_ms = block[scen]["mass_scenarios"]
            cur_df = block[scen]["differential_1S_pt2"]
            for mkey, mrec in cur_ms.items():
                nrec = nom_ms[mkey]
                diff_key = {
                    "9x275_tagged_L2p5": "9x275_L2p5_win2sig_bh1p0",
                    "9x130_tagged_L1": "9x130_L1_win2sig_bh1p0",
                    "9x130_tagged_L10": "9x130_L10_win2sig_bh1p0",
                }.get(mkey)
                drec = cur_df.get(diff_key, {}) if diff_key else {}
                for s in STATES:
                    st_c = mrec["states"][s]
                    st_n = nrec["states"][s]
                    fy = st_c["fitted_yield"]
                    sc = st_c["fitted_sigma_core_MeV"]
                    ret = st_c["expected_signal"] / st_n["expected_signal"] if st_n["expected_signal"] > 0 else 0.0
                    bh_ret = (
                        mrec["expected_bh_8_12_GeV"] / nrec["expected_bh_8_12_GeV"]
                        if nrec["expected_bh_8_12_GeV"] > 0
                        else 0.0
                    )
                    r_bs_812 = bh_ret / ret if ret > 0 else 0.0
                    rs_win = (
                        st_c["window_pm2sigma_signal"] / st_n["window_pm2sigma_signal"]
                        if st_n["window_pm2sigma_signal"] > 0
                        else 0.0
                    )
                    rb_win = (
                        st_c["window_pm2sigma_bh"] / st_n["window_pm2sigma_bh"]
                        if st_n["window_pm2sigma_bh"] > 0
                        else 0.0
                    )
                    r_bs_win = rb_win / rs_win if rs_win > 0 else 0.0
                    z0 = float(st_n["window_pm2sigma_S_over_sqrt_S_plus_B"])
                    z1 = float(st_c["window_pm2sigma_S_over_sqrt_S_plus_B"])
                    leff_loss = 100.0 * (1.0 - (z1 / z0) ** 2) if z0 > 0 else 0.0
                    csv_rows.append(
                        {
                            "selection_mode": mode_key,
                            "femc_scenario": scen,
                            "mass_scenario": mkey,
                            "energy": mrec["energy"],
                            "proton_selection": mrec["selection"],
                            "lumi_invfb": mrec["luminosity_invfb"],
                            "state": s,
                            "expected_signal": f"{st_c['expected_signal']:.4f}",
                            "signal_retention_vs_nominal": f"{ret:.4f}",
                            "signal_loss_percent": f"{100.0 * (1.0 - ret):.2f}",
                            "expected_bh_8_12_GeV": f"{mrec['expected_bh_8_12_GeV']:.4f}",
                            "bh_mc_error_8_12_GeV": f"{mrec['bh_mc_error_8_12_GeV']:.4f}",
                            "bh_retention_vs_nominal": f"{bh_ret:.4f}",
                            "selectivity_R_B_over_S_8_12": f"{r_bs_812:.4f}",
                            "selectivity_R_B_over_S_pm2sigma": f"{r_bs_win:.4f}",
                            "favors_background_pm2sigma": str(bool(r_bs_win > 1.0000001)),
                            "pm2sigma_purity_percent": f"{st_c['window_pm2sigma_purity_percent']:.2f}",
                            "fitted_yield": f"{fy['value']:.4f}",
                            "fitted_yield_err_low": "" if fy.get("error_low") is None else f"{fy['error_low']:.4f}",
                            "fitted_yield_err_high": "" if fy.get("error_high") is None else f"{fy['error_high']:.4f}",
                            "fitted_sigma_core_MeV": f"{sc['value']:.3f}",
                            "pm2sigma_S_over_sqrt_S_plus_B": f"{z1:.4f}",
                            "effective_lumi_loss_percent_pm2sigma": f"{leff_loss:.2f}",
                            "unfolded_1S_pt2_b_GeVminus2": (
                                f"{drec['b_slope_GeVminus2']:.4f}"
                                if (s == "1S" and drec.get("b_slope_GeVminus2") is not None)
                                else ""
                            ),
                            "unfolded_1S_pt2_status": drec.get("overall_status", "") if s == "1S" else "",
                        }
                    )

    out_csv = results_dir / "femc_descoping_summary.csv"
    with out_csv.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(csv_rows[0].keys()))
        writer.writeheader()
        writer.writerows(csv_rows)

    print("[5/5] Rendering 6-panel publication figure docs/plots/femc-descoping-signal-plus-bh.png...", flush=True)
    fig_res = render_femc_descoping_figure(
        fiducial_mass_by_scen=fiducial_mass_by_scen,
        fiducial_diff_by_scen=fiducial_diff_by_scen,
        xq2_summary=xq2_summary,
        half_plane_audit=half_plane_audit,
        descoping_summary=descoping_summary,
        output_path=plots_dir / "femc-descoping-signal-plus-bh.png",
    )
    print(f"Completed rematched fEMC descoping + BH study in {time.time() - t0:.1f}s -> {out_json}", flush=True)
    return {"json": str(out_json), "csv": str(out_csv), "figure": fig_res["output"]}


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--offline-dir", type=Path, default=REPO / "work/offline_studies")
    p.add_argument("--rematched-inputs", type=Path, default=REPO / "work/rematched-inputs")
    p.add_argument("--bh-candidates-dir", type=Path, default=REPO / "work/bh_full_candidates")
    p.add_argument(
        "--fiducial-nominal-results",
        type=Path,
        default=REPO / "analysis/data/bh_yee_fiducial",
    )
    p.add_argument(
        "--unfiltered-nominal-results",
        type=Path,
        default=REPO / "analysis/data/bh_yee_results",
    )
    p.add_argument("--results-dir", type=Path, default=REPO / "analysis/data/femc_descoping")
    p.add_argument("--plots-dir", type=Path, default=REPO / "docs/plots")
    p.add_argument("--mass-toys", type=int, default=400)
    p.add_argument("--diff-toys", type=int, default=400)
    p.add_argument("--workers", type=int, default=2)
    p.add_argument("--force-recompute", action="store_true")
    args = p.parse_args(argv)

    run_femc_study(
        offline_dir=args.offline_dir,
        rematched_inputs=args.rematched_inputs,
        bh_full_candidates_dir=args.bh_candidates_dir,
        fiducial_nominal_results_dir=args.fiducial_nominal_results,
        unfiltered_nominal_results_dir=args.unfiltered_nominal_results,
        results_dir=args.results_dir,
        plots_dir=args.plots_dir,
        mass_toys=args.mass_toys,
        diff_toys=args.diff_toys,
        workers=args.workers,
        force_recompute=args.force_recompute,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
