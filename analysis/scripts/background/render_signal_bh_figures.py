#!/usr/bin/env python3
"""Render publication-quality Signal + Bethe–Heitler figures from saved JSON results.

Reads only the deterministic JSON summaries in ``analysis/data/bh_yee_results/``
(no ROOT files or refitting required) and produces three figures:
  1. ``figure28-signal-plus-bh.png``: Paper Figure 28 configuration (9x275 GeV,
     2.5 fb^-1, proton-tagged) with the full 1,000-file/helicity Bethe–Heitler
     continuum included: (a) simultaneous 3-DSCB + smooth exponential continuum
     fit with continuum-subtracted resonance subpanel and parameter table, and
     (b) unfolded dsigma_{gamma p}/dp_T^2 (+-2 sigma mass window) with Signal+BH
     vs signal-only and ZEUS/CMS slope inset.
  2. ``differential-signal-plus-bh.png``: Four-panel proton-tagged differential
     summary showing (a) +-2 sigma vs +-3 sigma p_T^2 extraction at 9x275,
     (b) dsigma_{ep}/dy_Upsilon at 9x275, (c) sigma_{gamma p}(W) at 9x275, and
     (d) 9x130 Upsilon(1S) p_T^2 differential cross section at 1 vs 10 fb^-1.
  3. ``two-energy-signal-plus-bh.png``: Inclusive 10 fb^-1 two-energy (9x130 vs
     9x275) Signal + BH comparison across reconstructed m_{e+e-} (with simultaneous
     fits), p_{T,ee}, y_{ee}, and W_{gamma p} (AN Figs. 10–12).
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

REPO = Path(__file__).resolve().parents[3]
for sub in ("analysis/scripts/background", "plotting"):
    p = str(REPO / sub)
    if p not in sys.path:
        sys.path.insert(0, p)

from mass_fit_bh import STATES, continuum_probabilities
from upsilon_esr.common import COLORS, MARKERS, draw_intervals, set_style, state_label
from upsilon_esr.reconstruction import MASSES, SHAPE_NAMES, mass_probabilities


CAMPAIGN = "26.07.1 Campaign"
REFERENCE_COLOR = "#62676c"
BH_COLOR = "#437c9d"
BH_BAND_COLOR = "#cfdfeb"
FIT_COLOR = "#ce242b"


def _format_interval_cell(entry: dict[str, Any], decimals: int = 1) -> str:
    val = float(entry["value"])
    status = entry.get("status", "")
    if status == "TWO_SIDED" and entry.get("error_high") is not None and entry.get("error_low") is not None:
        eh = float(entry["error_high"])
        el = float(entry["error_low"])
        return rf"${val:.{decimals}f}^{{+{eh:.{decimals}f}}}_{{-{el:.{decimals}f}}}$"
    if status == "LOWER_AT_ZERO" and entry.get("upper") is not None:
        up = float(entry["upper"])
        if val < 0.05:
            return rf"$<{up:.{decimals}f}$"
        eh = float(up - val)
        return rf"${val:.{decimals}f}^{{+{eh:.{decimals}f}}}_{{-{val:.{decimals}f}}}$"
    return rf"${val:.{decimals}f}$"


def _dense_mass_curves(scen: dict[str, Any], scale_key: str = "bh_1p0x", model_key: str = "exp_quadratic"):
    edges = np.asarray(scen["edges_50MeV_GeV"], dtype=float)
    sbh = scen["signal_plus_bh"][scale_key]
    mfit = sbh["models"][model_key]
    nom = mfit["nominal_parameters"]
    shapes_up = scen["upstream_dscb_shapes"]

    dense_edges = np.linspace(edges[0], edges[-1], 1601)
    dense_x = 0.5 * (dense_edges[:-1] + dense_edges[1:])
    scale_50 = 0.05 / np.diff(dense_edges)

    offset = float(nom["common_mass_offset_GeV"])
    wscale = math.exp(float(nom["log_common_width_scale"]))

    state_curves = {}
    for s in STATES:
        sh = np.array([float(shapes_up[s][n]) for n in SHAPE_NAMES], dtype=float)
        sh[0] = MASSES[s] + offset
        sh[1] *= wscale
        yld = float(nom[f"yield_{s}"])
        binned_check = yld * mass_probabilities(edges, sh)
        saved_comp = np.asarray(mfit["fitted_components"][s], dtype=float)
        if not np.allclose(binned_check, saved_comp, rtol=1e-7, atol=1e-9):
            raise ValueError(f"Saved binned DSCB mismatch for {scen['scenario']} {s}")
        state_curves[s] = yld * mass_probabilities(dense_edges, sh) * scale_50

    b_params = []
    if model_key in ("exp_linear", "exp_quadratic"):
        b_params.append(float(nom["bkg_exp_slope"]))
    if model_key == "exp_quadratic":
        b_params.append(float(nom["bkg_exp_curvature"]))
    b_arr = np.asarray(b_params, dtype=float)
    bkg_binned_check = float(nom["yield_bkg"]) * continuum_probabilities(edges, model_key, b_arr)
    if not np.allclose(
        bkg_binned_check, np.asarray(mfit["fitted_components"]["background"], dtype=float), rtol=1e-7, atol=1e-9
    ):
        raise ValueError(f"Saved binned continuum mismatch for {scen['scenario']}")
    bkg_curve = float(nom["yield_bkg"]) * continuum_probabilities(dense_edges, model_key, b_arr) * scale_50
    total_curve = bkg_curve + sum(state_curves.values())

    return {
        "edges": edges,
        "asimov": np.asarray(mfit["asimov_total"], dtype=float),
        "bh_expected": np.asarray(mfit["expected_bh"], dtype=float),
        "bh_mc_err": np.asarray(sbh["bh_mc_error_50MeV"], dtype=float),
        "fitted_bkg_bins": np.asarray(mfit["fitted_components"]["background"], dtype=float),
        "dense_x": dense_x,
        "state_curves": state_curves,
        "bkg_curve": bkg_curve,
        "total_curve": total_curve,
        "intervals": mfit["intervals"],
        "fit_summary": mfit["fit_summary"],
    }


def render_figure28_signal_plus_bh(
    mass_data: dict[str, Any],
    diff_data: dict[str, Any],
    output_path: Path,
    *,
    subtitle_tag: str | None = None,
) -> dict[str, Any]:
    """Render Paper Figure 28 with full Bethe–Heitler continuum included."""
    set_style()
    scen = mass_data["9x275_tagged_L2p5"]
    curves = _dense_mass_curves(scen, "bh_1p0x", "exp_quadratic")

    fig = plt.figure(figsize=(7.6, 11.4))
    gs = fig.add_gridspec(
        3,
        1,
        height_ratios=[2.05, 0.95, 2.35],
        left=0.145,
        right=0.975,
        top=0.895,
        bottom=0.065,
        hspace=0.42,
    )
    # Tighten gap between top mass panel and continuum-subtracted subpanel
    gs_top = gs[0:2].subgridspec(2, 1, height_ratios=[2.15, 1.0], hspace=0.09)
    ax_m = fig.add_subplot(gs_top[0])
    ax_sub = fig.add_subplot(gs_top[1], sharex=ax_m)
    ax_pt2 = fig.add_subplot(gs[2])

    subtitle_line = f"{CAMPAIGN}  ·  Signal + Bethe–Heitler"
    if subtitle_tag:
        subtitle_line += f" ({subtitle_tag})"

    # Header above panel (a)
    header_a = [
        ax_m.text(
            0.0, 1.25, "ePIC Performance", transform=ax_m.transAxes,
            fontsize=16.5, weight="bold", ha="left", va="bottom",
        ),
        ax_m.text(
            0.0, 1.145, subtitle_line, transform=ax_m.transAxes,
            fontsize=12.0 if subtitle_tag else 12.5, ha="left", va="bottom",
        ),
        ax_m.text(
            0.0, 1.04, r"$e+p$, $9\times275$ GeV, $\mathcal{L}=2.5$ fb$^{-1}$ (proton-tagged)",
            transform=ax_m.transAxes, fontsize=12.5, ha="left", va="bottom",
        ),
        ax_m.text(
            1.0, 1.25, "(a)", transform=ax_m.transAxes,
            fontsize=15.5, ha="right", va="bottom",
        ),
    ]

    edges = curves["edges"]
    bh = curves["bh_expected"]
    bh_err = curves["bh_mc_err"]
    asimov = curves["asimov"]

    ax_m.stairs(
        np.maximum(bh + bh_err, 0.0),
        edges,
        baseline=np.maximum(bh - bh_err, 0.0),
        fill=True,
        color=BH_BAND_COLOR,
        zorder=1,
        label=r"BH MC stat. ($\pm 1\sigma$)",
    )
    ax_m.stairs(asimov, edges, color="black", lw=1.25, zorder=3, label="Signal + BH")
    ax_m.plot(curves["dense_x"], curves["total_curve"], color=FIT_COLOR, lw=2.1, zorder=5, label="3-DSCB + exp. fit")
    ax_m.plot(curves["dense_x"], curves["bkg_curve"], color=BH_COLOR, ls="--", lw=1.55, zorder=4, label="Fitted BH continuum")

    ax_m.set_xlim(edges[0], edges[-1])
    # Scale y-axis to the physical spectrum rather than single-event TFoam weight outliers
    non_outlier = bh_err <= 0.45 * np.maximum(bh, 1.0)
    phys_max = float(np.max(asimov[non_outlier])) if np.any(non_outlier) else float(curves["total_curve"].max())
    ymax_m = max(phys_max, float(curves["total_curve"].max())) * 1.95
    ax_m.set_ylim(0.0, ymax_m)
    ax_m.set_ylabel("Expected events\n/ 0.05 GeV", fontsize=12.5)
    plt.setp(ax_m.get_xticklabels(), visible=False)

    # White backing patch so off-scale vertical TFoam spikes never cross table text
    ax_m.add_patch(
        plt.Rectangle(
            (0.425, 0.485),
            0.565,
            0.505,
            transform=ax_m.transAxes,
            facecolor="white",
            edgecolor="none",
            alpha=0.96,
            zorder=7,
        )
    )

    # Annotate any off-scale single-event TFoam weight spike cleanly below the table
    outlier_bins = np.where(asimov > ymax_m)[0]
    for idx in outlier_bins:
        x_out = 0.5 * (edges[idx] + edges[idx + 1])
        ax_m.annotate(
            rf"TFoam outlier ({asimov[idx]:.0f}$\pm${bh_err[idx]:.0f})",
            xy=(x_out, ymax_m * 0.46),
            xytext=(x_out + 0.16, ymax_m * 0.34),
            ha="left",
            va="center",
            fontsize=8.8,
            color="#355c7d",
            bbox={"boxstyle": "round,pad=0.18", "fc": "white", "ec": "none", "alpha": 0.92},
            arrowprops={"arrowstyle": "->", "color": "#355c7d", "lw": 0.95},
            zorder=8,
        )

    leg_m = ax_m.legend(
        loc="upper left",
        bbox_to_anchor=(0.005, 0.985),
        frameon=False,
        fontsize=10.5,
        handlelength=1.5,
        labelspacing=0.22,
    )

    body = [
        [
            state_label(s),
            _format_interval_cell(curves["intervals"]["states"][s]["fitted_yield"], 1),
            _format_interval_cell(curves["intervals"]["states"][s]["fitted_sigma_core_MeV"], 1),
        ]
        for s in STATES
    ]
    tbl = ax_m.table(
        cellText=body,
        colLabels=["State", r"$N_{\mathrm{fit}}$", r"$\sigma_{\mathrm{core}}$ [MeV]"],
        cellLoc="center",
        colLoc="center",
        colWidths=[0.22, 0.36, 0.42],
        bbox=[0.43, 0.50, 0.56, 0.47],
        edges="open",
        zorder=10,
    )
    tbl.auto_set_font_size(False)
    tbl.set_fontsize(11.5)
    for (r_idx, c_idx), cell in tbl.get_celld().items():
        cell.PAD = 0.02
        cell.set_facecolor("white")
        if r_idx == 0:
            cell.set_text_props(weight="bold")
            cell.visible_edges = "TLR"
            cell.visible_edges = "B"
            cell.set_edgecolor("#777777")
            cell.set_linewidth(0.6)
        elif c_idx == 0:
            cell.set_text_props(color=COLORS[STATES[r_idx - 1]], weight="bold")

    # Continuum-subtracted subpanel showing the three Upsilon peaks clearly
    excess = asimov - curves["fitted_bkg_bins"]
    ax_sub.axhline(0.0, color="#888888", lw=0.8, zorder=1)
    ax_sub.stairs(excess, edges, color="black", lw=1.1, zorder=2, label="Data $-$ fitted cont.")
    for s in STATES:
        ax_sub.plot(
            curves["dense_x"],
            curves["state_curves"][s],
            color=COLORS[s],
            lw=1.55,
            ls="-",
            zorder=4,
            label=state_label(s),
        )
    sub_phys_max = float(np.max(excess[non_outlier])) if np.any(non_outlier) else 30.0
    peak_max = max(sub_phys_max, max(float(c.max()) for c in curves["state_curves"].values()))
    ax_sub.set_ylim(-9.0, peak_max * 1.45)
    ax_sub.set_ylabel("Subtracted\n/ 0.05 GeV", fontsize=11.0)
    ax_sub.set_xlabel(r"$m_{e^{+}e^{-}}$ [GeV]", loc="right", fontsize=13.0)
    leg_sub = ax_sub.legend(
        loc="upper left",
        bbox_to_anchor=(0.005, 0.98),
        ncol=2,
        frameon=True,
        facecolor="white",
        edgecolor="none",
        framealpha=0.88,
        fontsize=9.2,
        handlelength=1.3,
        columnspacing=0.9,
        labelspacing=0.2,
    )
    leg_sub.set_zorder(9)

    # Panel (b): 9x275 2.5 fb^-1 proton-tagged dsigma/dpT^2 (+-2 sigma mass window, Signal+BH)
    run_2sig = diff_data["runs"]["9x275_L2p5_win2sig_bh1p0"]["cases"]
    sig_only_slopes = diff_data["paper_signal_only_reference_slopes"]
    references = diff_data["slope_references"]

    displayed_states = []
    all_rows_pt2 = []
    for s in STATES:
        c_pt2 = run_2sig[s]["pt2"]
        fbins = c_pt2.get("slope_inference", {}).get("fit_bins_pb_per_GeV2", [])
        phys = c_pt2.get("physics_summary", {})
        if not fbins or phys.get("b_slope_GeVminus2") is None:
            continue
        # Only display states with finite two-sided/bounded points and converged slope fit
        valid_rows = [
            r for r in fbins
            if r["mean"] is not None and r["lower"] is not None and r["upper"] is not None and r["mean"] >= 0
        ]
        if not valid_rows:
            continue
        displayed_states.append(s)
        all_rows_pt2.extend(valid_rows)
        low = np.array([r["x_low"] for r in valid_rows], dtype=float)
        high = np.array([r["x_high"] for r in valid_rows], dtype=float)
        mean = np.array([r["mean"] for r in valid_rows], dtype=float)
        lo_y = np.array([max(0.0, r["lower"]) for r in valid_rows], dtype=float)
        hi_y = np.array([max(r["mean"], r["upper"]) for r in valid_rows], dtype=float)
        status_tag = "" if str(c_pt2.get("overall_status", "")).startswith("PASS") else " (exploratory)"
        draw_intervals(
            ax_pt2,
            0.5 * (low + high),
            mean,
            lo_y,
            hi_y,
            xerr=0.5 * (high - low),
            fmt=MARKERS[s],
            color=COLORS[s],
            label=state_label(s) + status_tag,
            ms=4.6,
            capsize=2,
            elinewidth=1.0,
            lw=1.0,
        )
        x_grid = np.linspace(0.0, 1.0, 240)
        amp = float(phys["amplitude_pb_per_GeV2"])
        b_val = float(phys["b_slope_GeVminus2"])
        ax_pt2.plot(x_grid, amp * np.exp(-b_val * x_grid), color=COLORS[s], ls="--", lw=1.25, alpha=0.9, zorder=1)
        for r in valid_rows:
            ax_pt2.plot(
                [r["x_low"], r["x_high"]],
                [r["fit_bin_average_pb_per_GeV2"]] * 2,
                color=COLORS[s],
                lw=1.6,
                alpha=0.9,
                zorder=1,
            )

    ax_pt2.set_xlabel(r"$p_{T,\Upsilon}^{2}$ [GeV$^2$]", fontsize=13.0)
    ax_pt2.set_ylabel(r"$d\sigma_{\gamma p}/dp_{T,\Upsilon}^{2}$ [pb/GeV$^2$]", fontsize=12.5)
    ax_pt2.set_yscale("log")
    ax_pt2.set_xlim(0.0, 1.0)

    pos_low = [r["lower"] for r in all_rows_pt2 if r["lower"] > 0]
    pos_mean = [r["mean"] for r in all_rows_pt2 if r["mean"] > 0]
    floor = min(min(pos_mean) / 4.5, min(pos_low) / 1.6) if pos_low else min(pos_mean) / 5.0
    max_up = max(r["upper"] for r in all_rows_pt2)
    ceiling = floor * (max_up / floor) ** 1.95
    ax_pt2.set_ylim(floor, ceiling)

    for s in displayed_states:
        fbins = run_2sig[s]["pt2"]["slope_inference"]["fit_bins_pb_per_GeV2"]
        zeros = [r for r in fbins if r["lower"] is not None and r["lower"] <= 0]
        if zeros:
            ax_pt2.plot(
                [0.5 * (r["x_low"] + r["x_high"]) for r in zeros],
                [floor * 1.08] * len(zeros),
                "v",
                color=COLORS[s],
                ms=3.5,
                clip_on=False,
            )

    handles, labels = ax_pt2.get_legend_handles_labels()
    handles.append(Line2D([], [], color="#555555", lw=1.4, ls="--"))
    labels.append(r"Fit ($\pm 2\sigma_m$, S+BH): $0<p_T^2<1$ GeV$^2$")
    leg_pt2 = ax_pt2.legend(
        handles,
        labels,
        loc="upper left",
        bbox_to_anchor=(0.005, 0.985),
        frameon=False,
        fontsize=10.5,
        labelspacing=0.23,
        handlelength=1.4,
    )
    ax_pt2.text(
        1.0, 1.03, "(b)", transform=ax_pt2.transAxes,
        fontsize=15.5, ha="right", va="bottom",
    )
    ax_pt2.text(
        0.0, 1.03, r"Unfolded $p_T^2$ spectrum ($\pm 2\sigma_m$ window, BH + cross-$\Upsilon$ modeled)",
        transform=ax_pt2.transAxes, fontsize=11.5, ha="left", va="bottom",
    )

    # Slope inset comparing Signal+BH (filled) vs Signal-only baseline (open) and ZEUS/CMS
    inset = ax_pt2.inset_axes([0.55, 0.49, 0.43, 0.46])
    inset.set_facecolor("white")
    x_labels = []
    slope_ceil = 8.8
    for pos, s in enumerate(displayed_states):
        phys = run_2sig[s]["pt2"]["physics_summary"]
        b_v = float(phys["b_slope_GeVminus2"])
        el = float(phys["b_err_low"] or 0.0)
        eh = float(phys["b_err_high"] or 0.0)
        slope_ceil = max(slope_ceil, (b_v + eh) * 1.25)
        inset.errorbar(
            pos - 0.11, b_v, yerr=[[el], [eh]],
            fmt=MARKERS[s], color=COLORS[s], mfc=COLORS[s],
            ms=4.5, capsize=2, elinewidth=1.0,
        )
        if s in sig_only_slopes:
            ref_s = sig_only_slopes[s]
            inset.errorbar(
                pos + 0.11, float(ref_s["b_slope_GeVminus2"]),
                yerr=[[float(ref_s["b_slope_err_low"])], [float(ref_s["b_slope_err_high"])]],
                fmt=MARKERS[s], color=COLORS[s], mfc="white",
                ms=4.5, capsize=2, elinewidth=0.9, alpha=0.85,
            )
            slope_ceil = max(slope_ceil, float(ref_s["b_interval_high"]) * 1.25)
        x_labels.append(state_label(s))

    for pos, ref in enumerate(references, len(displayed_states)):
        low_r = math.hypot(float(ref["stat_low"]), float(ref["syst_low"]))
        high_r = math.hypot(float(ref["stat_high"]), float(ref["syst_high"]))
        inset.errorbar(
            pos, float(ref["slope"]), yerr=[[low_r], [high_r]],
            fmt=MARKERS["1S"], color=REFERENCE_COLOR, mfc=REFERENCE_COLOR,
            ms=4.5, capsize=2, elinewidth=1.0,
        )
        x_labels.append(ref["experiment"])

    inset.set_xticks(range(len(x_labels)), x_labels, fontsize=9.5)
    for lbl, s in zip(inset.get_xticklabels(), displayed_states):
        lbl.set_color(COLORS[s])
    inset.set_ylabel(r"$b$ [GeV$^{-2}$]", fontsize=10.5, labelpad=2)
    inset.set_xlim(-0.55, len(x_labels) - 0.45)
    inset.set_ylim(0.0, min(slope_ceil, 16.0))
    inset.tick_params(axis="both", which="both", direction="in", top=True, right=True, labelsize=9.5)
    inset.legend(
        [
            Line2D([], [], marker="o", ls="none", color="#333333", mfc="#333333", ms=4.2),
            Line2D([], [], marker="o", ls="none", color="#333333", mfc="white", ms=4.2),
        ],
        ["S+BH", "S-only"],
        loc="upper left",
        frameon=False,
        fontsize=8.3,
        handletextpad=0.3,
        borderpad=0.2,
    )

    # Programmatic renderer overlap checks
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    tbl_box = tbl.get_window_extent(renderer)
    if tbl_box.overlaps(leg_m.get_window_extent(renderer)):
        raise RuntimeError("Figure 28 Signal+BH mass table overlaps legend")
    for h_txt in header_a:
        if h_txt.get_window_extent(renderer).overlaps(tbl_box):
            raise RuntimeError("Figure 28 Signal+BH mass table overlaps header")
    if inset.get_tightbbox(renderer).overlaps(leg_pt2.get_window_extent(renderer)):
        raise RuntimeError("Figure 28 Signal+BH slope inset overlaps pT2 legend")

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=220, bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)
    return {"output": str(output_path), "layout_verified": True}


def render_differential_summary(
    diff_data: dict[str, Any],
    output_path: Path,
    *,
    subtitle_tag: str | None = None,
    w_closure_data: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Render 4-panel differential extraction comparison (+-2sigma vs +-3sigma, y, W, and 9x130)."""
    set_style()
    fig, axes = plt.subplots(2, 2, figsize=(12.8, 9.6))
    fig.subplots_adjust(left=0.08, right=0.98, top=0.90, bottom=0.09, wspace=0.26, hspace=0.32)
    title_diff = r"Proton-tagged $\Upsilon \to e^{+}e^{-}$ differential extraction with Bethe–Heitler continuum"
    if subtitle_tag:
        title_diff += f" ({subtitle_tag})"
    fig.suptitle(
        title_diff,
        fontsize=14.8 if subtitle_tag else 15.5,
        weight="bold",
        y=0.965,
    )

    # (a) 9x275 2.5 fb^-1 Upsilon(1S) pT^2: +-2sigma vs +-3sigma vs Signal-only
    ax = axes[0, 0]
    series_a = [
        ("9x275_L2p5_win2sig_bh1p0", r"S+BH ($\pm 2\sigma_m$)", COLORS["1S"], "o", -0.008, "-"),
        ("9x275_L2p5_win3sig_bh1p0", r"S+BH ($\pm 3\sigma_m$)", "#D55E00", "s", 0.008, "--"),
        ("9x275_L2p5_win3sig_bh0p0", r"Signal-only ($\pm 3\sigma_m$)", "#333333", "^", 0.0, ":"),
    ]
    for rkey, label, col, mk, dx, ls in series_a:
        case = diff_data["runs"][rkey]["cases"]["1S"]["pt2"]
        fbins = case["slope_inference"]["fit_bins_pb_per_GeV2"]
        phys = case["physics_summary"]
        low = np.array([r["x_low"] for r in fbins])
        high = np.array([r["x_high"] for r in fbins])
        xc = 0.5 * (low + high) + dx
        mean = np.array([r["mean"] for r in fbins])
        lo = np.array([max(0.0, r["lower"]) for r in fbins])
        hi = np.array([max(r["mean"], r["upper"]) for r in fbins])
        b_v = phys["b_slope_GeVminus2"]
        b_el = phys["b_err_low"] or 0.0
        b_eh = phys["b_err_high"] or 0.0
        full_lbl = rf"{label}: $b={b_v:.2f}^{{+{b_eh:.2f}}}_{{-{b_el:.2f}}}$"
        draw_intervals(ax, xc, mean, lo, hi, fmt=mk, color=col, label=full_lbl, ms=4.8, capsize=2)
        xg = np.linspace(0.0, 1.0, 200)
        ax.plot(xg, phys["amplitude_pb_per_GeV2"] * np.exp(-b_v * xg), color=col, ls=ls, lw=1.3, alpha=0.85)
    ax.set_yscale("log")
    ax.set_xlim(0.0, 1.0)
    ax.set_xlabel(r"$p_{T,\Upsilon(1\mathrm{S})}^{2}$ [GeV$^2$]", fontsize=12)
    ax.set_ylabel(r"$d\sigma_{\gamma p}/dp_{T}^{2}$ [pb/GeV$^2$]", fontsize=12)
    ax.set_title(r"(a) $9\times275$ GeV, $2.5$ fb$^{-1}$: $\Upsilon(1\mathrm{S})$ mass-window comparison", fontsize=11.5)
    ax.legend(loc="upper right", frameon=False, fontsize=9.3)

    # (b) 9x275 2.5 fb^-1 dsigma_ep/dy_Upsilon (+-2sigma S+BH vs Signal-only)
    ax = axes[0, 1]
    ymax_y = 1.0
    y_statuses: dict[str, str] = {}
    for s in STATES:
        case_bh = diff_data["runs"]["9x275_L2p5_win2sig_bh1p0"]["cases"][s]["y"]
        st_y = str(case_bh.get("overall_status", "NOT_VALIDATED"))
        y_statuses[s] = st_y
        pts = case_bh.get("physics_summary", {}).get("points", [])
        valid_pts = [p for p in pts if p["lower"] is not None and p["upper"] is not None]
        if not valid_pts:
            continue
        low = np.array([p["bin_low"] for p in valid_pts])
        high = np.array([p["bin_high"] for p in valid_pts])
        val = np.array([p["value"] for p in valid_pts])
        lo = np.array([max(0.0, p["lower"]) for p in valid_pts])
        hi = np.array([max(p["value"], p["upper"]) for p in valid_pts])
        ymax_y = max(ymax_y, float(hi.max()))
        tag_y = "S+BH" if st_y == "PASS_CONDITIONAL" else "S+BH, cond. proj."
        draw_intervals(
            ax, 0.5 * (low + high), val, lo, hi, xerr=0.5 * (high - low),
            fmt=MARKERS[s], color=COLORS[s], label=f"{state_label(s)} ({tag_y})", ms=4.6, capsize=2,
        )
    case_1s_s0 = diff_data["runs"]["9x275_L2p5_win2sig_bh0p0"]["cases"]["1S"]["y"]
    pts_s0 = [p for p in case_1s_s0.get("physics_summary", {}).get("points", []) if p["lower"] is not None]
    if pts_s0:
        st_s0 = str(case_1s_s0.get("overall_status", "NOT_VALIDATED"))
        s0_tag = "S-only" if st_s0 == "PASS_CONDITIONAL" else "S-only, cond. proj."
        xc0 = np.array([0.5 * (p["bin_low"] + p["bin_high"]) + 0.04 for p in pts_s0])
        ax.errorbar(
            xc0, [p["value"] for p in pts_s0],
            yerr=[[p["value"] - p["lower"] for p in pts_s0], [p["upper"] - p["value"] for p in pts_s0]],
            fmt="o", color="#222222", mfc="white", ms=4.4, capsize=2, lw=0.9, label=rf"$\Upsilon(1\mathrm{{S}})$ ({s0_tag})",
        )
    all_y_valid = bool(y_statuses) and all(v == "PASS_CONDITIONAL" for v in y_statuses.values())
    ax.set_ylim(0.0, ymax_y * 1.42)
    ax.set_xlabel(r"$y_{\Upsilon}$ (laboratory)", fontsize=12)
    ax.set_ylabel(r"$d\sigma_{ep}/dy_{\Upsilon}$ [pb]", fontsize=12)
    ax.set_title(
        r"(b) $9\times275$ GeV, $2.5$ fb$^{-1}$: unfolded rapidity ($\pm 2\sigma_m$)"
        if all_y_valid
        else r"(b) $9\times275$ GeV, $2.5$ fb$^{-1}$: rapidity conditional projection ($\pm 2\sigma_m$)",
        fontsize=11.1,
    )
    ax.legend(loc="upper right", frameon=False, fontsize=8.8)

    # (c) 9x275 2.5 fb^-1 sigma_{gamma p}(W) (+-2sigma S+BH, fed with validation status)
    ax = axes[1, 0]
    ymax_w = 10.0
    w_statuses: dict[str, str] = {}
    for s in STATES:
        case_w = diff_data["runs"]["9x275_L2p5_win2sig_bh1p0"]["cases"][s]["w"]
        st_w = str(case_w.get("overall_status", "NOT_VALIDATED"))
        w_statuses[s] = st_w
        pts = [p for p in case_w.get("physics_summary", {}).get("points", []) if p["lower"] is not None and p["upper"] is not None]
        if not pts:
            continue
        low = np.array([p["bin_low"] for p in pts])
        high = np.array([p["bin_high"] for p in pts])
        val = np.array([p["value"] for p in pts])
        lo = np.array([max(0.0, p["lower"]) for p in pts])
        hi = np.array([max(p["value"], p["upper"]) for p in pts])
        ymax_w = max(ymax_w, float(hi.max()))
        tag_w = "window, PASS" if st_w == "PASS_CONDITIONAL" else "window, cond. proj."
        draw_intervals(
            ax, 0.5 * (low + high), val, lo, hi, xerr=0.5 * (high - low),
            fmt=MARKERS[s], color=COLORS[s], label=f"{state_label(s)} ({tag_w})", ms=4.6, capsize=2,
        )

    w_disjoint_1s_status = None
    if w_closure_data and "studies" in w_closure_data:
        w_study = (
            w_closure_data["studies"].get("9x275_reopt_5bin_win2sig_L2p5")
            or w_closure_data["studies"].get("9x275_reopt_4bin_win2sig_L2p5")
        )
        if w_study is not None:
            w_disjoint_1s_status = str(w_study.get("overall_validation_status", "CONDITIONAL_PROJECTION_NOT_VALIDATED"))
            j_ext = w_study["joint_mass_and_w_response_extraction"]["disjoint_A_to_B_raw"]
            w_ed = np.asarray(w_study["w_edges_GeV"], dtype=float)
            c_vals = np.asarray(j_ext["unfolded_1S_pb"], dtype=float)
            c_ivs = j_ext.get("intervals_68pct_pb") or []
            if len(c_ivs) == len(c_vals):
                c_lo = np.array([max(0.0, iv[0]) for iv in c_ivs], dtype=float)
                c_hi = np.array([max(c_vals[i], iv[1]) for i, iv in enumerate(c_ivs)], dtype=float)
                ymax_w = max(ymax_w, float(c_hi.max()))
                xc_d = 0.5 * (w_ed[:-1] + w_ed[1:])
                xerr_d = 0.5 * (w_ed[1:] - w_ed[:-1])
                d_tag = "validated" if w_disjoint_1s_status == "PASS_CONDITIONAL" else "5-bin, cond. proj."
                ax.errorbar(
                    xc_d,
                    c_vals,
                    xerr=xerr_d,
                    yerr=[np.maximum(0.0, c_vals - c_lo), np.maximum(0.0, c_hi - c_vals)],
                    fmt="D",
                    color="#111111",
                    mfc="white",
                    ms=4.5,
                    capsize=2,
                    lw=0.95,
                    ls="none",
                    label=rf"$\Upsilon(1\mathrm{{S}})$ disjoint mass+$W$ ({d_tag})",
                    zorder=5,
                )

    all_w_validated = (
        bool(w_statuses)
        and all(v == "PASS_CONDITIONAL" for v in w_statuses.values())
        and (w_disjoint_1s_status == "PASS_CONDITIONAL")
    )
    ax.set_xlim(20.0, 100.0)
    ax.set_ylim(0.0, ymax_w * 1.45)
    ax.set_xlabel(r"$W_{\gamma p}$ [GeV]", fontsize=12)
    ax.set_ylabel(r"$\langle\sigma_{\gamma p}\rangle$ [pb]", fontsize=12)
    ax.set_title(
        r"(c) $9\times275$ GeV, $2.5$ fb$^{-1}$: unfolded $W_{\gamma p}$ cross section ($\pm 2\sigma_m$)"
        if all_w_validated
        else r"(c) $9\times275$ GeV, $2.5$ fb$^{-1}$: $W_{\gamma p}$ conditional projection ($\pm 2\sigma_m$)",
        fontsize=11.1,
    )
    ax.legend(loc="upper left", frameon=False, fontsize=8.5)
    status_badge = (
        f"Window unfold: {w_statuses.get('1S', 'NOT_VALIDATED')}"
        + (f"\nDisjoint mass+W 1S: {w_disjoint_1s_status}" if w_disjoint_1s_status else "\nConditional projection (unvalidated)")
    )
    ax.text(
        0.97,
        0.05,
        status_badge,
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=7.9,
        color="#333333",
        bbox={"boxstyle": "round,pad=0.22", "fc": "white", "ec": "#cccccc", "alpha": 0.90},
    )

    # (d) 9x130 proton-tagged Upsilon(1S) pT^2 at 10.0 fb^-1 (+-2sigma vs +-3sigma vs Signal-only)
    ax = axes[1, 1]
    series_d = [
        ("9x130_L10_win2sig_bh1p0", r"S+BH ($\pm 2\sigma_m$)", "#0072B2", "o", -0.008, "-"),
        ("9x130_L10_win3sig_bh1p0", r"S+BH ($\pm 3\sigma_m$)", "#009E73", "s", 0.008, "--"),
        ("9x130_L10_win3sig_bh0p0", r"Signal-only ($\pm 3\sigma_m$)", "#333333", "^", 0.0, ":"),
    ]
    for rkey, lumi_lbl, col, mk, dx, ls in series_d:
        if rkey not in diff_data["runs"]:
            continue
        case = diff_data["runs"][rkey]["cases"]["1S"]["pt2"]
        fbins = case.get("slope_inference", {}).get("fit_bins_pb_per_GeV2", [])
        phys = case.get("physics_summary", {})
        if not fbins or phys.get("b_slope_GeVminus2") is None:
            continue
        low = np.array([r["x_low"] for r in fbins])
        high = np.array([r["x_high"] for r in fbins])
        mean = np.array([r["mean"] for r in fbins])
        lo = np.array([max(0.0, r["lower"]) for r in fbins])
        hi = np.array([max(r["mean"], r["upper"]) for r in fbins])
        b_v = phys["b_slope_GeVminus2"]
        b_el = phys["b_err_low"] or 0.0
        b_eh = phys["b_err_high"] or 0.0
        lbl = rf"{lumi_lbl}: $b={b_v:.2f}^{{+{b_eh:.2f}}}_{{-{b_el:.2f}}}$"
        draw_intervals(ax, 0.5 * (low + high) + dx, mean, lo, hi, fmt=mk, color=col, label=lbl, ms=4.8, capsize=2)
        xg = np.linspace(0.0, 1.0, 200)
        ax.plot(xg, phys["amplitude_pb_per_GeV2"] * np.exp(-b_v * xg), color=col, ls=ls, lw=1.35, alpha=0.85)
    ax.set_yscale("log")
    ax.set_xlim(0.0, 1.0)
    ax.set_xlabel(r"$p_{T,\Upsilon(1\mathrm{S})}^{2}$ [GeV$^2$]", fontsize=12)
    ax.set_ylabel(r"$d\sigma_{\gamma p}/dp_{T}^{2}$ [pb/GeV$^2$]", fontsize=12)
    ax.set_title(r"(d) $9\times130$ GeV, $10$ fb$^{-1}$: $\Upsilon(1\mathrm{S})$ mass-window comparison", fontsize=11.5)
    ax.legend(loc="upper right", frameon=False, fontsize=9.3)
    ax.text(
        0.03,
        0.05,
        r"At $1$ fb$^{-1}$: $S_{1\mathrm{S}}\approx 10$ in range (no feasible slope binning)",
        transform=ax.transAxes,
        fontsize=8.8,
        color="#444444",
    )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=200, bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)
    return {
        "output": str(output_path),
        "y_statuses": y_statuses,
        "w_window_statuses": w_statuses,
        "w_disjoint_closure_1S_status": w_disjoint_1s_status,
        "w_labeled_conditional_projection": not all_w_validated,
    }


def render_two_energy_comparison(
    mass_data: dict[str, Any],
    two_energy_data: dict[str, Any],
    output_path: Path,
    *,
    subtitle_tag: str | None = None,
) -> dict[str, Any]:
    """Render inclusive 10 fb^-1 two-energy (9x130 vs 9x275) Signal+BH comparison."""
    set_style()
    fig, axes = plt.subplots(2, 2, figsize=(13.0, 9.6))
    fig.subplots_adjust(left=0.08, right=0.98, top=0.90, bottom=0.09, wspace=0.25, hspace=0.33)
    title_te = r"Inclusive $10\ \mathrm{fb}^{-1}$ two-energy comparison ($9\times130$ vs $9\times275$ GeV): Signal + Bethe–Heitler"
    if subtitle_tag:
        title_te += f" ({subtitle_tag})"
    fig.suptitle(
        title_te,
        fontsize=14.0 if subtitle_tag else 15.0,
        weight="bold",
        y=0.965,
    )

    e_colors = {"9x130": "#0072B2", "9x275": "#D55E00"}
    te = two_energy_data["bh_1p0x"]

    # (a) Reconstructed dielectron mass 8–12 GeV (inclusive 10 fb^-1) + simultaneous fits
    ax = axes[0, 0]
    phys_ceil_a = 0.0
    outlier_notes_a = []
    for energy, scen_key in (("9x275", "9x275_inclusive_L10"), ("9x130", "9x130_inclusive_L10")):
        c = _dense_mass_curves(mass_data[scen_key], "bh_1p0x", "exp_quadratic")
        col = e_colors[energy]
        n1s = c["intervals"]["states"]["1S"]["fitted_yield"]
        ax.stairs(
            c["asimov"], c["edges"], color=col, lw=1.25, alpha=0.85,
            label=rf"${energy.replace('x', r'\times')}$ S+BH ($N_{{1\mathrm{{S}}}}={n1s['value']:.0f}$)",
        )
        ax.plot(c["dense_x"], c["total_curve"], color=col, lw=1.9)
        ax.plot(c["dense_x"], c["bkg_curve"], color=col, lw=1.1, ls="--", alpha=0.8)
        non_out = c["bh_mc_err"] <= 0.45 * np.maximum(c["bh_expected"], 1.0)
        if np.any(non_out):
            phys_ceil_a = max(phys_ceil_a, float(np.max(c["asimov"][non_out])))
        for idx in np.where(~non_out)[0]:
            if c["asimov"][idx] > 650.0:
                outlier_notes_a.append((0.5 * (c["edges"][idx] + c["edges"][idx + 1]), float(c["asimov"][idx]), col))
    ymax_a = max(phys_ceil_a * 1.32, float(c["total_curve"].max()) * 1.4)
    ax.set_xlim(8.0, 12.0)
    ax.set_ylim(0.0, ymax_a)
    for x_o, y_o, col_o in outlier_notes_a:
        ax.annotate(
            f"TFoam outlier ({y_o:.0f})",
            xy=(x_o, ymax_a * 0.99),
            xytext=(x_o - 0.15, ymax_a * 0.84),
            ha="right",
            fontsize=8.6,
            color=col_o,
            bbox={"boxstyle": "round,pad=0.15", "fc": "white", "ec": "none", "alpha": 0.88},
            arrowprops={"arrowstyle": "->", "color": col_o, "lw": 0.9},
        )
    ax.set_xlabel(r"Reconstructed $m_{e^{+}e^{-}}$ [GeV]", fontsize=12)
    ax.set_ylabel("Expected events / 0.05 GeV", fontsize=12)
    ax.set_title(r"(a) Inclusive $m_{e^{+}e^{-}}$ ($8$–$12$ GeV): 3-DSCB + exp. continuum fits", fontsize=11.5)
    ax.legend(loc="upper right", frameon=False, fontsize=9.5)

    # (b) Reconstructed dielectron pT inside Upsilon(1S) +-2sigma window
    ax = axes[0, 1]
    pt_panel = te["panels"]["upsilon_1S_pm_2sigma"]["quarkonium"]["reco_pT"]
    pt_edges = np.asarray(pt_panel["edges"], dtype=float)
    for energy in ("9x275", "9x130"):
        col = e_colors[energy]
        ed = pt_panel["energies"][energy]
        tot = np.asarray(ed["signal_plus_bh"], dtype=float)
        sig = np.asarray(ed["signal_all_states"], dtype=float)
        ax.stairs(tot, pt_edges, color=col, lw=1.55, label=rf"${energy.replace('x', r'\times')}$ S+BH ({tot.sum():.0f})")
        ax.stairs(sig, pt_edges, color=col, lw=1.25, ls=":", label=rf"${energy.replace('x', r'\times')}$ Signal ({sig.sum():.0f})")
    ax.set_xlim(pt_edges[0], pt_edges[-1])
    ax.set_ylim(bottom=0.0)
    ax.set_xlabel(r"Reconstructed $p_{T,e^{+}e^{-}}$ [GeV]", fontsize=12)
    ax.set_ylabel("Expected events / 0.04 GeV", fontsize=12)
    ax.set_title(r"(b) Inclusive $\Upsilon(1\mathrm{S})$ $\pm 2\sigma_m$ window: transverse momentum", fontsize=11.5)
    ax.legend(loc="upper right", frameon=False, fontsize=9.2)

    # (c) Reconstructed dielectron rapidity y inside Upsilon(1S) +-2sigma window
    ax = axes[1, 0]
    y_panel = te["panels"]["upsilon_1S_pm_2sigma"]["quarkonium"]["reco_y"]
    y_edges = np.asarray(y_panel["edges"], dtype=float)
    for energy in ("9x275", "9x130"):
        col = e_colors[energy]
        ed = y_panel["energies"][energy]
        tot = np.asarray(ed["signal_plus_bh"], dtype=float)
        sig = np.asarray(ed["signal_all_states"], dtype=float)
        ax.stairs(tot, y_edges, color=col, lw=1.55, label=rf"${energy.replace('x', r'\times')}$ S+BH")
        ax.stairs(sig, y_edges, color=col, lw=1.25, ls=":", label=rf"${energy.replace('x', r'\times')}$ Signal")
    ax.set_xlim(-2.5, 3.5)
    ax.set_ylim(bottom=0.0)
    ax.set_xlabel(r"Reconstructed $y_{e^{+}e^{-}}$", fontsize=12)
    ax.set_ylabel("Expected events / 0.16", fontsize=12)
    ax.set_title(r"(c) Inclusive $\Upsilon(1\mathrm{S})$ $\pm 2\sigma_m$ window: dielectron rapidity", fontsize=11.5)
    ax.legend(loc="upper left", frameon=False, fontsize=9.2)

    # (d) Reconstructed W_{gamma p} inside Upsilon(1S) +-2sigma window
    ax = axes[1, 1]
    w_panel = te["panels"]["upsilon_1S_pm_2sigma"]["quarkonium"]["reco_W"]
    w_edges = np.asarray(w_panel["edges"], dtype=float)
    for energy in ("9x275", "9x130"):
        col = e_colors[energy]
        ed = w_panel["energies"][energy]
        tot = np.asarray(ed["signal_plus_bh"], dtype=float)
        sig = np.asarray(ed["signal_all_states"], dtype=float)
        ax.stairs(tot, w_edges, color=col, lw=1.55, label=rf"${energy.replace('x', r'\times')}$ S+BH")
        ax.stairs(sig, w_edges, color=col, lw=1.25, ls=":", label=rf"${energy.replace('x', r'\times')}$ Signal")
    ax.set_xlim(15.0, 100.0)
    ax.set_ylim(bottom=0.0)
    ax.set_xlabel(r"Reconstructed $W_{\gamma p}$ [GeV]", fontsize=12)
    ax.set_ylabel("Expected events / 2 GeV", fontsize=12)
    ax.set_title(r"(d) Inclusive $\Upsilon(1\mathrm{S})$ $\pm 2\sigma_m$ window: $W_{\gamma p}$ spectrum", fontsize=11.5)
    ax.legend(loc="upper right", frameon=False, fontsize=9.2)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=200, bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)
    return {"output": str(output_path)}


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results-dir", type=Path, default=REPO / "analysis/data/bh_yee_results")
    p.add_argument("--plots-dir", type=Path, default=REPO / "docs/plots")
    p.add_argument(
        "--name-tag",
        default="",
        help="Optional filename tag (e.g. 'fiducial' -> figure28-fiducial-signal-plus-bh.png)",
    )
    p.add_argument(
        "--subtitle-tag",
        default=None,
        help="Optional subtitle annotation (e.g. 'offline daughter fiducial')",
    )
    args = p.parse_args(argv)

    mass_data = json.loads((args.results_dir / "mass_fits_with_bh.json").read_text())
    diff_data = json.loads((args.results_dir / "differential_with_bh.json").read_text())
    two_energy_data = json.loads((args.results_dir / "two_energy_inclusive_bh.json").read_text())
    w_closure_path = args.results_dir / "w_disjoint_closure.json"
    w_closure_data = json.loads(w_closure_path.read_text()) if w_closure_path.is_file() else None

    mid = f"-{args.name_tag.strip('-')}" if args.name_tag.strip("-") else ""
    out1 = render_figure28_signal_plus_bh(
        mass_data,
        diff_data,
        args.plots_dir / f"figure28{mid}-signal-plus-bh.png",
        subtitle_tag=args.subtitle_tag,
    )
    out2 = render_differential_summary(
        diff_data,
        args.plots_dir / f"differential{mid}-signal-plus-bh.png",
        subtitle_tag=args.subtitle_tag,
        w_closure_data=w_closure_data,
    )
    out3 = render_two_energy_comparison(
        mass_data,
        two_energy_data,
        args.plots_dir / f"two-energy{mid}-signal-plus-bh.png",
        subtitle_tag=args.subtitle_tag,
    )
    print(json.dumps({"rendered": [out1, out2, out3]}, indent=2))


if __name__ == "__main__":
    main()
