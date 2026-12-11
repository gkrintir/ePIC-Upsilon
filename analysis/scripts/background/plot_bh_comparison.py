#!/usr/bin/env python3
"""Plot a luminosity-normalized --figure28 projection from project_bh.py."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def render(result, output):
    labels = {"conditional generator benchmark": "Conditional projection   ·   Independent EpIC cross-section benchmark",
              "production-run normalization": "Original EpIC run normalization"}
    mode = result["mode"]
    if mode not in labels or "figure28" not in result:
        raise ValueError("A luminosity-normalized project_bh.py --figure28 result is required")
    data = result["figure28"]
    if (result["setting"], result["selection"]) != ("9x275-hiacc", "proton-tagged"):
        raise ValueError("The Figure 28 signal requires proton-tagged 9×275 high-acceptance optics")
    edges = np.asarray(data["mass_edges_GeV"], float)
    if len(edges) != 81 or not np.allclose(edges, np.linspace(8, 12, 81)):
        raise ValueError("Expected 50 MeV bins spanning 8–12 GeV")

    def bins(key):
        values = np.asarray(data[key], float)
        if values.shape != (len(edges) - 1,) or not np.all(np.isfinite(values) & (values >= 0)):
            raise ValueError(f"Invalid projected mass histogram: {key}")
        return values

    bg, total, err = (bins(k) for k in ["bh_expected", "signal_plus_bh_expected", "bh_template_mc_error"])
    states = {s: bins(s) for s in ("1S", "2S", "3S")}
    if not np.allclose(bg + sum(states.values()), total):
        raise ValueError("The combined spectrum differs from its signal and background components")
    n_selected = sum(sum(c["raw_counts"]) for c in result["components"].values())
    n_generated = sum(c["n_generated"] for c in result["components"].values())
    fig, (ax, detail) = plt.subplots(2, 1, figsize=(8.4, 6.6), sharex=True,
                                     gridspec_kw={"height_ratios": [1.85, 1]})
    fig.subplots_adjust(left=.12, right=.97, bottom=.12, top=.79, hspace=.17)
    fig.text(.12, .95, "Exclusive dielectrons with a tagged proton", fontsize=17, weight="bold")
    lumi = result["luminosity_fb_inv"]
    fig.text(.12, .905, rf"$9\times275$ GeV $ep$   ·   High-acceptance optics   ·   {lumi:g} fb$^{{-1}}$",
             fontsize=11)
    fig.text(.12, .855, labels[mode], fontsize=11, weight="bold", color="#8b3916")

    ax.stairs(np.maximum(bg + err, 0), edges, baseline=np.maximum(bg - err, 0),
              fill=True, color="#cfdfeb", label="BH template MC uncertainty (1σ)")
    ax.stairs(total, edges, color="#182631", linewidth=1.8,
              label=f"Signal + BH  ({total.sum():,.1f})")
    ax.stairs(bg, edges, color="#437c9d", linestyle="--", linewidth=1.4,
              label=f"Bethe–Heitler  ({bg.sum():,.1f})")
    ax.set_ylabel("Expected events / 50 MeV")
    handles, legend = ax.get_legend_handles_labels()
    ax.legend([handles[i] for i in (1, 2, 0)], [legend[i] for i in (1, 2, 0)],
              loc="upper right", frameon=True, framealpha=.95, edgecolor="none", fontsize=9)
    for (s, hist), color in zip(states.items(), ("#0072B2", "#D55E00", "#009E73")):
        detail.stairs(hist, edges, color=color, linewidth=1.6,
                      label=rf"$\Upsilon({s})$  ({hist.sum():.1f})")
    detail.set_ylabel("Signal events / 50 MeV")
    detail.set_xlabel(r"Reconstructed $m_{e^+e^-}$ [GeV]", fontsize=11)
    detail.legend(loc="upper right", frameon=False, fontsize=9)
    for panel in (ax, detail):
        panel.set_xlim(edges[0], edges[-1])
        panel.set_ylim(bottom=0)
        panel.spines[["top", "right"]].set_visible(False)
        panel.grid(axis="y", alpha=.17)
        panel.set_axisbelow(True)
    fig.text(.12, .025, f"The BH detector sample has {n_selected:,} selected events out of {n_generated:,} generated. "
             "The band shows finite MC statistics.", fontsize=8.5, color="#37434d")
    fig.savefig(output, dpi=180, bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("projection", type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    try:
        render(json.loads(args.projection.read_text()), args.output)
    except (KeyError, OSError, TypeError, ValueError) as exc:
        parser.exit(2, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
    main()
