#!/usr/bin/env python3
"""Plot the dielectron mass fit and the extracted high-W Υ(1S) cross section."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def render(report, output):
    p = report["plot"]
    edges = np.asarray(p["mass_edges_GeV"], dtype=float)
    if edges.shape != (81,) or not np.allclose(edges, np.linspace(8., 12., 81)):
        raise ValueError("The closure figure requires 50 MeV mass bins spanning 8–12 GeV")
    if p["w_range_GeV"] != [65, 100]:
        raise ValueError("The closure figure requires the 65–100 GeV W bin")

    def histogram(key):
        values = np.asarray(p[key], dtype=float)
        if values.shape != (80,) or not np.all(np.isfinite(values) & (values >= 0)):
            raise ValueError(f"Invalid expected histogram for {key}")
        return values

    data, total, bh, one_s = map(histogram, ("data_expected", "fit_total", "fit_bh", "fit_1s"))
    if np.any(bh + one_s > total + 1e-8 * np.maximum(1., total)):
        raise ValueError("Signal plus BH exceeds the total fitted expectation")
    lo, hi = p["window_GeV"]
    if not edges[0] <= lo < hi <= edges[-1]:
        raise ValueError("Invalid mass window")

    reference, naive, fit, matched = (float(p[k]) for k in
                                     ("reference_pb", "naive_pb", "fit_pb", "matched_fit_pb"))
    independent_interval = np.asarray(p["profile_interval_pb"], float)
    matched_interval = np.asarray(p["matched_interval_pb"], float)
    for value, interval in ((fit, independent_interval), (matched, matched_interval)):
        if (interval.shape != (2,) or not np.isfinite(interval).all()
                or not 0 <= interval[0] <= value <= interval[1]):
            raise ValueError("Invalid central value or fixed-shape profile interval")
    if not np.all(np.isfinite([reference, naive])) or min(reference, naive) < 0:
        raise ValueError("Invalid reference or all-candidate estimate")

    navy, blue, rust = "#19394c", "#217ea3", "#a64712"
    fig = plt.figure(figsize=(9.4, 8.0))
    grid = fig.add_gridspec(2, 1, height_ratios=[1.7, 1.0], left=.23, right=.95,
                            bottom=.16, top=.81, hspace=.66)
    mass = fig.add_subplot(grid[0])
    sigma = fig.add_subplot(grid[1])
    fig.text(.045, .95, "Extracting the Υ(1S) cross section", fontsize=20, weight="bold", color=navy)
    fig.text(.045, .902, rf"Tagged $ep$  ·  9 × 275 GeV  ·  {p['luminosity_fb_inv']:g} fb$^{{-1}}$"
             "  ·  High-acceptance optics", fontsize=11)
    fig.text(.045, .858, "Simulation with the conditional Bethe–Heitler benchmark",
             fontsize=11, weight="bold", color=rust)

    mass.set_title(r"Mass fit in reconstructed $W_{\gamma p}$ = 65–100 GeV",
                   fontsize=12, loc="left", pad=8)
    window = mass.axvspan(lo, hi, color="#efddb0", alpha=.56, linewidth=0)
    background = mass.stairs(bh, edges, fill=True, facecolor="#cbe3ef", edgecolor=blue, linewidth=1.1)
    curve = mass.stairs(total, edges, color=navy, linewidth=1.6)
    signal = mass.stairs(one_s, edges, color=rust, linewidth=1.5)
    points, = mass.plot((edges[1:] + edges[:-1]) / 2, data, "o", color=navy,
                        markerfacecolor="white", markeredgewidth=.85, markersize=3.5)
    mass.legend([points, curve, background, signal, window],
                ["Independent S + BH input", "Total fit", "Fitted BH", "Fitted Υ(1S)", "1S count window"],
                loc="upper right", ncol=2, fontsize=8.1, frameon=True, framealpha=.93,
                edgecolor="none", columnspacing=1.15, handlelength=1.8)
    mass.set_ylim(0, 1.19 * max(1., data.max(), total.max()))
    mass.set_xlim(edges[0], edges[-1])
    mass.set_ylabel("Expected events / 50 MeV")
    mass.set_xlabel(r"Reconstructed $m_{e^+e^-}$  [GeV]")
    mass.grid(axis="y", color="#e0e6e9", linewidth=.7)

    sigma.set_title(r"Cross section in true $W_{\gamma p}$ = 65–100 GeV",
                    fontsize=12, loc="left", pad=8)
    labels = ["Original signal-only", "All window pairs as 1S", "Fit to independent BH", "Fit to matched BH"]
    limit = max(reference, naive, independent_interval[1], matched_interval[1], 1.)
    sigma.axvline(reference, color="#8c9fa8", linestyle=":", linewidth=1.2)
    for y, value, interval, color in [(3, reference, None, navy), (2, naive, None, rust),
                                       (1, fit, independent_interval, blue),
                                       (0, matched, matched_interval, blue)]:
        if interval is None:
            sigma.plot(value, y, "D" if y == 3 else "o", markerfacecolor="white",
                       color=color, markersize=6, markeredgewidth=1.5)
            label = f"{value:.1f} pb"
            start = value
        else:
            sigma.errorbar(value, y, xerr=np.array([[value - interval[0]], [interval[1] - value]]),
                           fmt="o", ms=6, capsize=4, color=color, linewidth=1.8)
            label = f"{value:.1f} pb   [{interval[0]:.1f}, {interval[1]:.1f}]"
            start = interval[1]
        on_right = start > .73 * limit
        if on_right and interval is not None:
            start = interval[0]
        sigma.annotate(label, (start, y), xytext=(-7 if on_right else 7, 0), textcoords="offset points",
                       ha="right" if on_right else "left", va="center", color=color,
                       fontsize=9.1, weight="semibold")
    sigma.set_xlim(0., 1.055 * limit)
    sigma.set_ylim(-.55, 3.55)
    sigma.set_yticks([3, 2, 1, 0], labels)
    sigma.tick_params(axis="y", length=0, pad=8)
    sigma.set_xlabel(r"$\sigma(\gamma p\rightarrow\Upsilon(1S)p)$  [pb]")
    sigma.grid(axis="x", color="#e0e6e9", linewidth=.7)
    sigma.spines["left"].set_visible(False)
    for ax in (mass, sigma):
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
    fig.text(.045, .06, "The independent input and the fitted template use disjoint detector files. "
             "The matched input uses the fitted BH shape.", color="#3b535f", fontsize=9)
    fig.text(.045, .034, r"Intervals use $\Delta(-2\ln L)=1$ with the mass shapes and response held fixed.",
             color="#3b535f", fontsize=9)
    try:
        fig.savefig(output, dpi=180, bbox_inches="tight")
    finally:
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    try:
        render(json.loads(args.report.read_text()), args.output)
    except (KeyError, OSError, TypeError, ValueError) as exc:
        parser.exit(2, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
    main()
