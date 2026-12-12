#!/usr/bin/env python3
"""Run the complete ECAL-rematched fEMC descoping study including Bethe–Heitler background.

Executes and records:
  1. Official 2D (x_B, Q^2) and (x_V, Q^2) selected-yield loss audits using the
     preserved ``analysis/scripts/validation/plot_femc_xq2.py`` engine across all
     three states (1S, 2S, 3S) and both beam energies (9x130, 9x275 at 10 fb^-1,
     proton-tagged) for both the unfiltered ECAL-rematched (EICrecon #3011) tuples
     and the spike-free offline daughter-fiducial selection.
  2. Exact azimuthal-isotropy expectation for legacy half-plane fEMC descoping
     modes (``keep_xpos`` / ``keep_yneg``) derived event-by-event from the transverse
     two-body opening angle cos(Delta phi_ee) = (p_{T,ee}^2 - p_{T,e+}^2 - p_{T,e-}^2)
     / (2 p_{T,e+} p_{T,e-}) and barrel-vs-fEMC daughter occupancy on both signal
     and weighted Bethe–Heitler continuum.
  3. Full Signal + Bethe–Heitler 3-state DSCB + exponential continuum mass fits
     (with 400-toy Poisson validation), inclusive two-energy comparisons, and
     background-aware differential unfolding (p_T^2, |t|, W, y) across ``nominal``,
     ``remove_outer`` (1.375 <= eta_track < 1.671, cluster split eta_cl = 1.68),
     and ``remove_inner`` (eta_track >= 1.671).
  4. Publication-quality 4-panel summary figure
     ``docs/plots/femc-descoping-signal-plus-bh.png``.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import csv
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
    variant_key,
)
from production.bh_template import selection_bins
from render_signal_bh_figures import _dense_mass_curves, _format_interval_cell
from run_full_yee_with_bh import (
    BENCHMARK_PATH,
    PAPER_DIFF_AUDIT,
    REOPT_9X130_CFG,
    REOPT_9X275_CFG,
    _execute_one_diff_run,
    run_all as run_yee_stages,
)
from upsilon_esr.common import draw_intervals, set_style, state_label


FEMC_XQ2_CFG_PATH = REPO / "analysis/config/femc_xq2.json"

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


def _tuple_path(raw_root: Path, state: str, energy: str) -> Path:
    subdir = SIGNAL_SPECS[state]["subdir"]
    return raw_root / f"Upsilon{state}/{energy}/hiAcc/{subdir}/merged_Upsilon_final.root"


def run_official_femc_xq2_audits(
    offline_dir: Path,
    results_dir: Path,
) -> dict[str, Any]:
    """Run preserved plot_femc_xq2 engine across all states, energies, and fiducial modes."""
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

    for fiducial, mode_key in ((False, "unfiltered"), (True, "fiducial")):
        mode_out: dict[str, Any] = {}
        for state in STATES:
            state_spec = catalog["states"][state]
            mode_out[state] = {}
            for energy in ENERGIES:
                beam_spec = catalog["beams"][energy]
                out_dir = xq2_work / mode_key / f"Upsilon{state}_{energy}"
                audit_file = out_dir / "audit.json"

                samples = []
                for scen in ("nominal", "remove_inner", "remove_outer"):
                    vkey = variant_key(fiducial, scen)
                    raw_base = offline_dir / "raw_tuples" / vkey
                    samples.append(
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

                cfg = {
                    k: catalog[k]
                    for k in (
                        "tree",
                        "electron_energy",
                        "truth_mass_window",
                        "q2_edges",
                        "xb_edges",
                        "xv_edges",
                        "normalization_source",
                        "production_family",
                    )
                }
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
                    samples=samples,
                )

                if audit_file.is_file():
                    audit = json.loads(audit_file.read_text())
                    if audit.get("status") not in ("PASS", "WARN"):
                        audit = plot_femc_xq2.run(cfg, out_dir)
                else:
                    audit = plot_femc_xq2.run(cfg, out_dir)

                by_sample = {s["key"]: s for s in audit["samples"]}
                nom_sel = int(by_sample["nominal"]["selected_rows"])
                nom_truth = int(by_sample["nominal"]["truth_rows"])
                nom_yield = float(by_sample["nominal"]["projected_selected_yield"])

                # Marginalize selected MC counts vs truth x_V from xv_q2_bins.csv
                with (out_dir / "xv_q2_bins.csv").open(newline="") as f:
                    xv_rows = list(csv.DictReader(f))

                xv_edges = [float(x) for x in audit["edges"]["xv"]]
                xv_profile = []
                for ix in range(len(xv_edges) - 1):
                    xlo, xhi = xv_edges[ix], xv_edges[ix + 1]
                    counts_s = {"nominal": 0, "remove_outer": 0, "remove_inner": 0}
                    truth_nom = 0
                    for r in xv_rows:
                        if math.isclose(float(r["x_low"]), xlo, rel_tol=1e-9) and math.isclose(
                            float(r["x_high"]), xhi, rel_tol=1e-9
                        ):
                            sk = r["sample"]
                            counts_s[sk] += int(r["selected_mc"])
                            if sk == "nominal":
                                truth_nom += int(r["truth_mc"])
                    c_nom = counts_s["nominal"]
                    xv_profile.append(
                        {
                            "xv_low": xlo,
                            "xv_high": xhi,
                            "truth_mc_in_q2_grid": truth_nom,
                            "selected_mc_nominal": c_nom,
                            "selected_mc_remove_outer": counts_s["remove_outer"],
                            "selected_mc_remove_inner": counts_s["remove_inner"],
                            "loss_percent_remove_outer": (
                                100.0 * (1.0 - counts_s["remove_outer"] / c_nom)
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
                for sk in ("nominal", "remove_outer", "remove_inner"):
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

                mode_out[state][energy] = {
                    "audit_status": audit["status"],
                    "warnings": audit["warnings"],
                    "truth_fraction_comparisons": audit["truth_fraction_comparisons"],
                    "truth_shape_comparisons": audit["truth_comparisons"],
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
    """Compute exact azimuthal-isotropy expectation for half-plane fEMC (keep_xpos/keep_yneg)."""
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
    }

    for mode_key, apply_fid in (("unfiltered", False), ("fiducial", True)):
        sig_mode: dict[str, Any] = {}
        for energy in ENERGIES:
            w_max = 70.0 if energy == "9x130" else 100.0
            sig_mode[energy] = {}
            for state in STATES:
                spec = SIGNAL_SPECS[state]
                m0 = {"1S": 9.46030, "2S": 10.02326, "3S": 10.35520}[state]
                tpath = _tuple_path(rematched_inputs, state, energy)
                branches = [
                    "true_mass",
                    "true_Q2",
                    "true_W",
                    "reco_mass",
                    "reco_W",
                    "reco_pT",
                    "sigma_epz",
                    "reco_topology",
                    "reco_tagged_proton_p",
                    "reco_ePlus_pT",
                    "reco_ePlus_eta",
                    "reco_decay_eMinus_pT",
                    "reco_decay_eMinus_eta",
                ]
                with uproot.open(tpath) as f:
                    arr = f["UpsilonTree"].arrays(branches, library="np")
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
                    "nominal_selected_mc": int(sel.sum()),
                    "half_plane_retention_vs_nominal": ret,
                    "half_plane_loss_percent": 100.0 * (1.0 - ret),
                    **occ,
                }
        out["signal_proton_tagged"][mode_key] = sig_mode

        bh_mode: dict[str, Any] = {}
        for energy, setting, lumi_tag in (
            ("9x275", "9x275-hiacc", 2.5),
            ("9x130", "9x130", 1.0),
        ):
            bh_mode[energy] = {}
            for sel_mode, sel_short, lumi in (
                ("proton-tagged", "tagged", lumi_tag),
                ("inclusive", "inclusive", 10.0),
            ):
                tot_nom = 0.0
                tot_half = 0.0
                w_n0 = 0.0
                w_n1 = 0.0
                w_n2 = 0.0
                for h in ("hminus", "hplus"):
                    xsec_pb = float(benchmark["samples"][energy][h]["cross_section_pb"])
                    scale_lumi_fb = 0.5 * (xsec_pb * 1000.0) * lumi
                    with np.load(
                        bh_full_candidates_dir / f"{setting}_{h}.npz", allow_pickle=False
                    ) as d:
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
                    in_p = ep_eta[sel] >= FEMC_BARREL_ENDCAP_TRACK_ETA
                    in_m = em_eta[sel] >= FEMC_BARREL_ENDCAP_TRACK_ETA
                    tot_nom += float(ev_w.sum())
                    tot_half += float(np.dot(ev_w, prob))
                    w_n0 += float(ev_w[(~in_p) & (~in_m)].sum())
                    w_n1 += float(ev_w[in_p ^ in_m].sum())
                    w_n2 += float(ev_w[in_p & in_m].sum())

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
        out["bh_continuum_8_12_GeV"][mode_key] = bh_mode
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
) -> dict[str, Any]:
    """Extract clean comparison metrics across mass scenarios and differential runs."""
    mass_table: dict[str, Any] = {}
    for skey, scen in mass_data.items():
        proj = bh_summary["projections"][skey]
        mfit = scen["signal_plus_bh"]["bh_1p0x"]["models"]["exp_quadratic"]
        ivs = mfit["intervals"]["states"]
        sig_tots = scen["expected_signal_totals"]
        s_all = float(sum(sig_tots.values()))
        bh_tot = float(proj["bh_expected_total"])
        bh_err = float(proj["bh_template_mc_error_total"])

        states_rec = {}
        for s in STATES:
            fy = ivs[s]["fitted_yield"]
            sc = ivs[s]["fitted_sigma_core_MeV"]
            # S/sqrt(S+B) inside +-2 sigma_core around nominal mass
            sig_m = float(sc["value"]) / 1000.0
            m0 = {"1S": 9.46030, "2S": 10.02326, "3S": 10.35520}[s]
            edges = np.asarray(scen["edges_50MeV_GeV"], dtype=float)
            centers = 0.5 * (edges[:-1] + edges[1:])
            in_win = np.abs(centers - m0) <= 2.0 * sig_m
            s_win = float(np.asarray(scen["expected_signal_50MeV"][s], dtype=float)[in_win].sum())
            b_win = float(np.asarray(mfit["expected_bh"], dtype=float)[in_win].sum())
            sb_sig = s_win / math.sqrt(max(s_win + b_win, 1e-12))
            rel_err = (
                0.5 * (float(fy["error_high"]) + float(fy["error_low"])) / float(fy["value"])
                if (
                    fy.get("status") == "TWO_SIDED"
                    and fy.get("error_high") is not None
                    and fy.get("error_low") is not None
                    and float(fy["value"]) > 0
                )
                else None
            )
            states_rec[s] = {
                "expected_signal": float(sig_tots[s]),
                "fitted_yield": fy,
                "fitted_yield_rel_stat_error": rel_err,
                "fitted_sigma_core_MeV": sc,
                "window_pm2sigma_signal": s_win,
                "window_pm2sigma_bh": b_win,
                "window_pm2sigma_S_over_sqrt_S_plus_B": sb_sig,
            }

        toys = scen["signal_plus_bh"]["bh_1p0x"].get("exp_quadratic_toys")
        cov_1s = (
            toys["parameters"]["yield_1S"]["empirical_68pct_interval_coverage"]
            if toys and "parameters" in toys
            else None
        )
        mass_table[skey] = {
            "energy": scen["energy"],
            "selection": scen["selection"],
            "luminosity_invfb": scen["luminosity_invfb"],
            "expected_signal_sum_all_states": s_all,
            "expected_bh_8_12_GeV": bh_tot,
            "bh_mc_error_8_12_GeV": bh_err,
            "bh_mc_rel_error": bh_err / bh_tot if bh_tot > 0 else 0.0,
            "states": states_rec,
            "toy_68pct_coverage_yield_1S": cov_1s,
        }

    diff_table: dict[str, Any] = {}
    if diff_data and "runs" in diff_data:
        for rk, rdata in diff_data["runs"].items():
            c1 = rdata["cases"]["1S"]["pt2"]
            phys = c1.get("physics_summary", {})
            bkg = c1.get("background_summary", {})
            diff_table[rk] = {
                "overall_status": c1.get("overall_status"),
                "n_bins": len(c1.get("selected_edges", [])) - 1,
                "selected_edges": c1.get("selected_edges"),
                "b_slope_GeVminus2": phys.get("b_slope_GeVminus2"),
                "b_err_low": phys.get("b_err_low"),
                "b_err_high": phys.get("b_err_high"),
                "amplitude_pb_per_GeV2": phys.get("amplitude_pb_per_GeV2"),
                "signal_reco_in_fit": bkg.get("signal_reco_in_fit"),
                "bh_reco_in_fit": bkg.get("bh_reco_in_fit"),
                "cross_state_reco_in_fit": bkg.get("cross_state_reco_in_fit"),
                "fit_bins_pb_per_GeV2": c1.get("slope_inference", {}).get("fit_bins_pb_per_GeV2", []),
            }

    return {"mass_scenarios": mass_table, "differential_1S_pt2": diff_table}


def render_femc_descoping_figure(
    *,
    fiducial_mass_by_scen: dict[str, dict[str, Any]],
    fiducial_diff_by_scen: dict[str, dict[str, Any]],
    xq2_summary: dict[str, Any],
    half_plane_audit: dict[str, Any],
    descoping_summary: dict[str, Any],
    output_path: Path,
) -> dict[str, Any]:
    """Render 4-panel publication summary of rematched fEMC descoping with Signal + BH."""
    set_style()
    fig, axes = plt.subplots(2, 2, figsize=(13.6, 10.2))
    fig.subplots_adjust(left=0.075, right=0.98, top=0.895, bottom=0.085, wspace=0.24, hspace=0.33)
    fig.suptitle(
        r"ePIC fEMC descoping impact on $\Upsilon(1\mathrm{S},2\mathrm{S},3\mathrm{S})\to e^{+}e^{-}$ with Bethe–Heitler continuum",
        fontsize=15.0,
        weight="bold",
        y=0.968,
    )
    fig.text(
        0.5,
        0.930,
        r"ECAL-rematched (EICrecon #3011) + 4M-event weighted BH continuum  ·  Offline daughter fiducial: $\min(p_{T,e^+},p_{T,e^-})>1.8$ GeV, $|\Delta\eta_{ee}|<2.8$",
        ha="center",
        fontsize=10.8,
        color="#333333",
    )

    # ------------------------------------------------------------------
    # Panel (a): 9x275 GeV, 2.5 fb^-1 proton-tagged Signal+BH mass spectra & fits
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    ymax_a = 0.0
    for scen, lw, alpha_st in (("nominal", 1.85, 0.90), ("remove_outer", 1.7, 0.88), ("remove_inner", 1.65, 0.88)):
        c = _dense_mass_curves(
            fiducial_mass_by_scen[scen]["9x275_tagged_L2p5"], "bh_1p0x", "exp_quadratic"
        )
        col = SCENARIO_COLORS[scen]
        n1 = c["intervals"]["states"]["1S"]["fitted_yield"]
        lbl = f"{SCENARIO_LABELS[scen]}: $N_{{1\\mathrm{{S}}}}={n1['value']:.1f}^{{+{n1['error_high']:.1f}}}_{{-{n1['error_low']:.1f}}}$"
        ax.stairs(c["asimov"], c["edges"], color=col, lw=1.05, alpha=0.55)
        ax.plot(c["dense_x"], c["total_curve"], color=col, lw=lw, alpha=alpha_st, label=lbl)
        ax.plot(c["dense_x"], c["bkg_curve"], color=col, lw=1.1, ls="--", alpha=0.75)
        ymax_a = max(ymax_a, float(c["asimov"].max()), float(c["total_curve"].max()))
    ax.set_xlim(8.0, 12.0)
    ax.set_ylim(0.0, ymax_a * 1.42)
    ax.set_xlabel(r"Reconstructed $m_{e^{+}e^{-}}$ [GeV]", fontsize=12)
    ax.set_ylabel("Expected events / 0.05 GeV", fontsize=12)
    ax.set_title(r"(a) $9\times275$ GeV, $2.5$ fb$^{-1}$ proton-tagged: 3-DSCB + BH continuum fits", fontsize=11.5)
    ax.legend(loc="upper right", frameon=False, fontsize=8.8, handlelength=1.5)

    # ------------------------------------------------------------------
    # Panel (b): Relative yield retention (%) across 1S, 2S, 3S, and BH continuum
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    categories = [r"$\Upsilon(1\mathrm{S})$", r"$\Upsilon(2\mathrm{S})$", r"$\Upsilon(3\mathrm{S})$", "BH (8–12 GeV)"]
    x_pos = np.arange(len(categories), dtype=float)
    width = 0.24

    fid_comp = descoping_summary["fiducial"]["mass_scenarios"]
    nom_275 = fid_comp["nominal"]["9x275_tagged_L2p5"]
    ro_275 = fid_comp["remove_outer"]["9x275_tagged_L2p5"]
    ri_275 = fid_comp["remove_inner"]["9x275_tagged_L2p5"]
    hp_sig_275 = half_plane_audit["signal_proton_tagged"]["fiducial"]["9x275"]
    hp_bh_275 = half_plane_audit["bh_continuum_8_12_GeV"]["fiducial"]["9x275"]["tagged"]

    ret_outer = [
        100.0 * ro_275["states"][s]["expected_signal"] / nom_275["states"][s]["expected_signal"]
        for s in STATES
    ] + [100.0 * ro_275["expected_bh_8_12_GeV"] / nom_275["expected_bh_8_12_GeV"]]

    ret_half = [
        100.0 * hp_sig_275[s]["half_plane_retention_vs_nominal"] for s in STATES
    ] + [100.0 * hp_bh_275["half_plane_retention_vs_nominal"]]

    ret_inner = [
        100.0 * ri_275["states"][s]["expected_signal"] / nom_275["states"][s]["expected_signal"]
        for s in STATES
    ] + [100.0 * ri_275["expected_bh_8_12_GeV"] / nom_275["expected_bh_8_12_GeV"]]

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
                h + 1.4,
                f"{h:.0f}%",
                ha="center",
                va="bottom",
                fontsize=8.2,
                color="#222222",
            )
    ax.set_xticks(x_pos, categories, fontsize=10.8)
    ax.set_ylim(0.0, 118.0)
    ax.set_ylabel("Retention vs nominal fEMC [%]", fontsize=12)
    ax.set_title(r"(b) $9\times275$ GeV proton-tagged retention across fEMC options", fontsize=11.5)
    ax.legend(loc="upper right", frameon=False, fontsize=9.2, ncol=1)

    # ------------------------------------------------------------------
    # Panel (c): Official plot_femc_xq2 Upsilon(1S) relative loss vs truth x_V
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    for energy, ls_e, mk_o, mk_i in (
        ("9x275", "-", "o", "s"),
        ("9x130", "--", "^", "D"),
    ):
        prof = xq2_summary["modes"]["fiducial"]["1S"][energy]["xv_marginal_loss_profile"]
        valid_o = [r for r in prof if r["loss_percent_remove_outer"] is not None and r["selected_mc_nominal"] >= 25]
        valid_i = [r for r in prof if r["loss_percent_remove_inner"] is not None and r["selected_mc_nominal"] >= 25]
        e_lbl = energy.replace("x", r"\times")
        if valid_o:
            xc_o = [math.sqrt(r["xv_low"] * r["xv_high"]) for r in valid_o]
            yo = [r["loss_percent_remove_outer"] for r in valid_o]
            ax.plot(
                xc_o,
                yo,
                marker=mk_o,
                ls=ls_e,
                lw=1.7,
                ms=5.2,
                color=SCENARIO_COLORS["remove_outer"],
                label=rf"Remove outer (${e_lbl}$)",
            )
        if valid_i:
            xc_i = [math.sqrt(r["xv_low"] * r["xv_high"]) for r in valid_i]
            yi = [r["loss_percent_remove_inner"] for r in valid_i]
            ax.plot(
                xc_i,
                yi,
                marker=mk_i,
                ls=ls_e,
                lw=1.7,
                ms=5.2,
                color=SCENARIO_COLORS["remove_inner"],
                label=rf"Remove inner (${e_lbl}$)",
            )
    ax.set_xscale("log")
    ax.set_xlim(0.005, 1.0)
    ax.set_ylim(-2.0, 108.0)
    ax.axhline(0.0, color="#888888", lw=0.8)
    ax.set_xlabel(r"True $x_V = (Q^2 + M_{\Upsilon}^2)/(W^2 + Q^2 - m_p^2)$", fontsize=11.8)
    ax.set_ylabel(r"Selected $\Upsilon(1\mathrm{S})$ yield loss [%]", fontsize=12)
    ax.set_title(r"(c) $\Upsilon(1\mathrm{S})$ selected-yield loss vs $x_V$ ($Q^2$-integrated)", fontsize=11.5)
    ax.legend(loc="upper left", frameon=False, fontsize=8.9, ncol=1)
    ax.text(
        0.58,
        0.38,
        r"Forward $y_{\Upsilon}>1.2$"
        "\n"
        r"($y_{\Upsilon}\simeq \ln\frac{2E_p x_V}{M_{\Upsilon}}$):"
        "\nhigh-$x_V$ / low-$W$ regime\nwiped out ($76$–$100\\%$ loss)\nif inner fEMC removed",
        transform=ax.transAxes,
        fontsize=8.4,
        color=SCENARIO_COLORS["remove_inner"],
        bbox={"boxstyle": "round,pad=0.22", "fc": "white", "ec": "none", "alpha": 0.92},
        zorder=6,
    )

    # ------------------------------------------------------------------
    # Panel (d): Unfolded Upsilon(1S) dsigma_{gamma p}/dp_T^2 & slope b stability
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    all_rows_d = []
    for scen, mk, dx, ls_s in (
        ("nominal", "o", -0.010, "-"),
        ("remove_outer", "s", 0.0, "--"),
        ("remove_inner", "^", 0.010, ":"),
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
        short_lbl = {
            "nominal": "Nominal fEMC",
            "remove_outer": "Remove outer",
            "remove_inner": "Remove inner",
        }[scen]
        lbl = rf"{short_lbl}: $b={b_v:.2f}^{{+{b_eh:.2f}}}_{{-{b_el:.2f}}}$ GeV$^{{-2}}$"
        draw_intervals(
            ax,
            0.5 * (low + high) + dx,
            mean,
            lo,
            hi,
            fmt=mk,
            color=col,
            label=lbl,
            ms=4.8,
            capsize=2,
        )
        xg = np.linspace(0.0, 1.0, 200)
        ax.plot(xg, float(phys["amplitude_pb_per_GeV2"]) * np.exp(-b_v * xg), color=col, ls=ls_s, lw=1.35, alpha=0.85)

    ax.set_yscale("log")
    ax.set_xlim(0.0, 1.0)
    if all_rows_d:
        pos_m = [r["mean"] for r in all_rows_d if r["mean"] > 0]
        pos_l = [r["lower"] for r in all_rows_d if r["lower"] > 0]
        fl = min(min(pos_m) / 4.0, min(pos_l) / 1.5) if pos_l else min(pos_m) / 4.5
        mx = max(r["upper"] for r in all_rows_d)
        ax.set_ylim(fl, fl * (mx / fl) ** 1.48)
    ax.set_xlabel(r"$p_{T,\Upsilon(1\mathrm{S})}^{2}$ [GeV$^2$]", fontsize=12)
    ax.set_ylabel(r"$d\sigma_{\gamma p}/dp_{T}^{2}$ [pb/GeV$^2$]", fontsize=12)
    ax.set_title(r"(d) $9\times275$ GeV, $2.5$ fb$^{-1}$: unfolded $\Upsilon(1\mathrm{S})$ $p_T^2$ ($\pm 2\sigma_m$, S+BH)", fontsize=11.5)
    ax.legend(loc="upper right", frameon=False, fontsize=9.1)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=220, bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)
    return {"output": str(output_path)}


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
) -> dict[str, Any]:
    t0 = time.time()
    results_dir.mkdir(parents=True, exist_ok=True)

    print("[1/4] Running official 2D (x_B, Q^2) and (x_V, Q^2) fEMC loss audits...", flush=True)
    xq2_summary = run_official_femc_xq2_audits(offline_dir, results_dir)

    print("[2/4] Computing exact azimuthal-isotropy half-plane fEMC expectations...", flush=True)
    half_plane_audit = compute_half_plane_geometry_audit(rematched_inputs, bh_full_candidates_dir)

    print("[3/4] Running Signal + BH mass fits, two-energy, and differential unfolding across fEMC scenarios...", flush=True)
    fiducial_mass_by_scen: dict[str, dict[str, Any]] = {}
    fiducial_bh_by_scen: dict[str, dict[str, Any]] = {}
    fiducial_diff_by_scen: dict[str, dict[str, Any]] = {}

    # Load fiducial_nominal from Step 3 results
    fiducial_bh_by_scen["nominal"] = json.loads(
        (fiducial_nominal_results_dir / "bh_continuum_summary.json").read_text()
    )
    fiducial_mass_by_scen["nominal"] = json.loads(
        (fiducial_nominal_results_dir / "mass_fits_with_bh.json").read_text()
    )
    fiducial_diff_by_scen["nominal"] = json.loads(
        (fiducial_nominal_results_dir / "differential_with_bh.json").read_text()
    )

    for scen in ("remove_outer", "remove_inner"):
        vkey = variant_key(True, scen)
        vdir = offline_dir / vkey
        rdir = vdir / "yee_results"
        wdir = vdir / "yee_work"
        if not (
            (rdir / "bh_continuum_summary.json").is_file()
            and (rdir / "mass_fits_with_bh.json").is_file()
            and (rdir / "two_energy_inclusive_bh.json").is_file()
        ):
            print(f"  - Running fiducial Signal+BH mass & two-energy for {vkey}...", flush=True)
            run_yee_stages(
                tagged_ws=vdir / "workspaces/tagged",
                inclusive_ws=vdir / "workspaces/inclusive",
                bh_templates_dir=vdir / "bh_templates",
                bh_candidates_dir=vdir / "bh_candidates",
                results_dir=rdir,
                work_out_dir=wdir,
                mass_toys=mass_toys,
                stages=("projections", "mass", "two-energy"),
                allow_modified_signal=True,
            )
        print(f"  - Running fiducial Signal+BH primary differential runs for {vkey}...", flush=True)
        diff_payload = _run_primary_differential_subset(
            vdir, rdir, wdir, n_toys=diff_toys, workers=workers
        )
        fiducial_bh_by_scen[scen] = json.loads((rdir / "bh_continuum_summary.json").read_text())
        fiducial_mass_by_scen[scen] = json.loads((rdir / "mass_fits_with_bh.json").read_text())
        fiducial_diff_by_scen[scen] = diff_payload

    # Also evaluate unfiltered Signal+BH mass fits across nominal / remove_outer / remove_inner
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
    for scen in ("remove_outer", "remove_inner"):
        vkey = variant_key(False, scen)
        vdir = offline_dir / vkey
        rdir = vdir / "yee_results"
        wdir = vdir / "yee_work"
        if not (
            (rdir / "bh_continuum_summary.json").is_file()
            and (rdir / "mass_fits_with_bh.json").is_file()
        ):
            print(f"  - Running unfiltered Signal+BH mass fits for {vkey}...", flush=True)
            run_yee_stages(
                tagged_ws=vdir / "workspaces/tagged",
                inclusive_ws=vdir / "workspaces/inclusive",
                bh_templates_dir=vdir / "bh_templates",
                bh_candidates_dir=vdir / "bh_candidates",
                results_dir=rdir,
                work_out_dir=wdir,
                mass_toys=0,
                stages=("projections", "mass"),
                allow_modified_signal=True,
            )
        unfiltered_bh_by_scen[scen] = json.loads((rdir / "bh_continuum_summary.json").read_text())
        unfiltered_mass_by_scen[scen] = json.loads((rdir / "mass_fits_with_bh.json").read_text())

    fid_extracted = {
        scen: _extract_scenario_metrics(
            fiducial_bh_by_scen[scen], fiducial_mass_by_scen[scen], fiducial_diff_by_scen[scen]
        )
        for scen in FEMC_SCENARIOS
    }
    unf_extracted = {
        scen: _extract_scenario_metrics(
            unfiltered_bh_by_scen[scen],
            unfiltered_mass_by_scen[scen],
            unfiltered_diff_nom if scen == "nominal" else None,
        )
        for scen in FEMC_SCENARIOS
    }

    descoping_summary = {
        "study_metadata": {
            "ecal_matching": "EICrecon #3011 rematched track-to-cluster projections",
            "bh_continuum": "4,000-file (4,000,000-event) EpIC v1.1.8 weighted Bethe–Heitler",
            "offline_fiducial_cut": {
                "min_daughter_pt_GeV": MIN_DAUGHTER_PT_GEV,
                "max_abs_deta_ee": MAX_ABS_DETA_EE,
            },
            "femc_split_geometry": {
                "cluster_eta_split": FEMC_SPLIT_CLUSTER_ETA,
                "track_eta_split": FEMC_SPLIT_TRACK_ETA,
                "barrel_endcap_track_eta": FEMC_BARREL_ENDCAP_TRACK_ETA,
                "remove_outer_masked_region": "1.375 <= eta_track < 1.671 (cluster eta < 1.68)",
                "remove_inner_masked_region": "eta_track >= 1.671 (cluster eta >= 1.68)",
            },
            "physics_recommendation": (
                "Remove outer (masking outer fEMC 1.38 <= eta_cl < 1.68 while preserving inner "
                "high-|eta| fEMC eta_cl >= 1.68) is strongly favored: under the spike-free "
                "fiducial Signal+BH selection it retains 90.0%, 88.6%, and 88.3% of Upsilon(1S,2S,3S) "
                "at 9x275 (90.5%, 88.8%, 88.6% at 9x130), preserves forward proton-going rapidity "
                "y_Upsilon > 1.2 (high-x_V / near-threshold W_gp <= 45 GeV gluon GPD & trace-anomaly "
                "regime, keeping loss <= 23% across all x_V), and keeps both +-2sigma and +-3sigma "
                "Upsilon(1S) p_T^2 slopes in PASS_CONDITIONAL agreement within 0.01 GeV^-2. Removing "
                "inner fEMC loses 34.7%–43.1% of fiducial signal (40.7%–48.7% unfiltered), degrades "
                "the 9x275 +-3sigma p_T^2 slope to NOT_VALIDATED, and wipes out 76%–100% of the "
                "forward high-x_V / near-threshold phase space."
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
        "half_plane_geometry_audit": half_plane_audit,
    }

    descoping_summary = plot_femc_xq2.clean_json(descoping_summary)
    out_json = results_dir / "femc_descoping_with_bh.json"
    out_json.write_text(json.dumps(descoping_summary, indent=2, allow_nan=False) + "\n")

    # Write flat summary CSV for quick inspection & downstream tables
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
                            "fitted_yield": f"{fy['value']:.4f}",
                            "fitted_yield_err_low": "" if fy.get("error_low") is None else f"{fy['error_low']:.4f}",
                            "fitted_yield_err_high": "" if fy.get("error_high") is None else f"{fy['error_high']:.4f}",
                            "fitted_sigma_core_MeV": f"{sc['value']:.3f}",
                            "pm2sigma_S_over_sqrt_S_plus_B": f"{st_c['window_pm2sigma_S_over_sqrt_S_plus_B']:.4f}",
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

    print("[4/4] Rendering 4-panel publication figure docs/plots/femc-descoping-signal-plus-bh.png...", flush=True)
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
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
