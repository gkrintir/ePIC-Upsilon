"""Render paired PFAlpha neutral-remnant comparisons from setting-level aggregates."""
import argparse
import json
import math
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

SETTINGS = (
    ("exclusive-Upsilon1S-Ditau", "9 × 130 GeV", "IP6 ep"),
    ("exclusive-Upsilon1S-hiacc-Ditau", "9 × 275 GeV", "High acceptance"),
    ("exclusive-Upsilon1S-hidiv-Ditau", "9 × 275 GeV", "High divergence"),
)
CHANNELS = (("all", "All"), ("ee", "ee"), ("emu", "eμ"), ("mumu", "μμ"),
            ("eh", "eh"), ("muh", "μh"), ("hh", "hh"))
VARIANTS = (
    ("pfalpha_ecal_proxy", "ECAL remnants", "#00746B", "o", -.14),
    ("pfalpha_ecal_hcal_proxy", "ECAL + HCAL remnants", "#B14A1F", "s", .14),
)


def plot_rows(sample):
    """Extract the paired vector-error statistic for each generated channel."""
    rows = []
    for key, label in CHANNELS:
        summary = sample["all_channels"] if key == "all" else sample["channels"].get(key)
        n = 0 if summary is None else summary["paired_events"]
        points = []
        for variant, *_ in VARIANTS:
            if n == 0:
                points.append((None, None))
                continue
            entry = summary["vector_error_GeV"][variant]["paired_vs_efzero"]
            delta, se = entry["mean_delta"], entry["se_mean_delta"]
            if not math.isfinite(delta):
                raise ValueError("a nonempty sample needs a finite paired mean")
            if n > 1 and (se is None or not math.isfinite(se) or se < 0):
                raise ValueError("a sample with two or more pairs needs a finite standard error")
            points.append((delta, se))
        rows.append((label, n, points))
    return rows


def render(data, out):
    """Draw differences of mean vector error, relative to EFZero on identical events."""
    plots = [plot_rows(data["samples"][key]) for key, *_ in SETTINGS]
    endpoints = [0.]
    for rows in plots:
        for _, _, points in rows:
            for delta, se in points:
                if delta is not None:
                    endpoints.extend((delta - (se or 0.), delta + (se or 0.)))
    lo, hi = min(endpoints), max(endpoints)
    pad = .09 * max(hi-lo, .01)
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 6.1), sharex=True)
    fig.subplots_adjust(left=.119, right=.985, bottom=.195, top=.685, wspace=.60)
    ink = "#183247"
    fig.suptitle("Effect of PFAlpha neutral remnants on missing transverse momentum",
                 x=.035, y=.967, ha="left", fontsize=18, fontweight="bold", color=ink)
    fig.text(.035, .89, "Exclusive Υ(1S) → ττ   ·   Double-tagged events   ·   Same charged particles and beam tags for each estimate",
             color="#41566A", fontsize=11)
    fig.legend([Line2D([], [], color=col, marker=m, markersize=6.3, linewidth=1.6)
                for _, _, col, m, _ in VARIANTS],
               [v[1] for v in VARIANTS], ncol=2, frameon=False,
               loc="upper left", bbox_to_anchor=(.032, .853), borderaxespad=0, handlelength=1.8,
               title="PFAlpha neutral-remnant proxy", alignment="left", title_fontsize=10, fontsize=10)
    for panel, ((_, title, optics), rows) in enumerate(zip(SETTINGS, plots, strict=True)):
        ax = axes[panel]
        ax.set_axisbelow(True)
        ax.axhspan(-.44, .44, color="#eaf1f4", zorder=0)
        ax.axvline(0., color="#536776", lw=1.2, zorder=1)
        ax.grid(axis="x", color="#DAE1E5", lw=.6, zorder=0)
        for iy, (_, _, points) in enumerate(rows):
            for (_, _, color, marker, shift), (delta, se) in zip(VARIANTS, points, strict=True):
                if delta is not None:
                    ax.errorbar(delta, iy+shift, xerr=se, fmt=marker, color=color, markersize=5,
                                elinewidth=1.3, capsize=2.2, zorder=3)
        ax.set_xlim(lo-pad, hi+pad)
        ax.set_ylim(6.58, -.58)
        ax.set_yticks(range(len(rows)), [f"{label}   {n:,}" for label, n, _ in rows],
                      fontfamily="DejaVu Sans Mono", fontsize=8.6)
        ax.get_yticklabels()[0].set_fontweight("bold")
        ax.tick_params(axis="y", length=0, pad=6, labelcolor=ink)
        ax.tick_params(axis="x", labelsize=9, length=3, color="#8C9AA1", labelcolor=ink)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        ax.spines["bottom"].set_color("#B4C1C8")
        ax.xaxis.set_major_locator(MaxNLocator(nbins=6, steps=[1, 2, 2.5, 5, 10]))
        ax.text(0., 1.075, title, transform=ax.transAxes, ha="left", color=ink, weight="bold", fontsize=13)
        ax.text(0., 1.013, optics, transform=ax.transAxes, ha="left", color="#42596B", fontsize=10)
    fig.text(.5, .105, "Change in mean transverse-vector error relative to EFZero (GeV)",
             ha="center", color=ink, fontsize=12, weight="bold")
    fig.text(.035, .054, "Error is the distance to the generated sum of neutrino transverse momenta. "
             "Negative values mean a smaller error. Bars show one paired MC standard error.", fontsize=9,
             color="#41566A")
    fig.text(.035, .023, "Rows give the generated decay channel and number of paired events. "
             "The two 9 × 275 optics share generated events and are evaluated separately.", fontsize=9,
             color="#41566A")
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=145, facecolor="white")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("summary", type=Path)
    ap.add_argument("out", type=Path)
    args = ap.parse_args()
    render(json.loads(args.summary.read_text()), args.out)


if __name__ == "__main__":
    main()
