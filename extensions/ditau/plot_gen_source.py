"""Replot the negative-leg angular comparison from a saved source audit."""

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def plot(path, out):
    samples = json.loads(Path(path).read_text())["samples"]
    choices = [
        (samples["exclusive-Upsilon1S-Ditau"]["ee_control"], "9 × 130 ep"),
        (
            samples["exclusive-Upsilon1S-hiacc-Ditau"]["ee_control"],
            "9 × 275 high acceptance",
        ),
    ]
    fig, axs = plt.subplots(1, 2, figsize=(9.5, 3.7), sharex=True, sharey=True)
    for ax, (record, label) in zip(axs, choices, strict=True):
        a = record["decay_angle"]
        edges = np.array(a["cos_bin_edges"])
        centers = (edges[:-1] + edges[1:]) / 2
        for mode, name, color, marker in (
            ("tau", "τ⁻ in ττ", "#116b6b", "o"),
            ("e", "e⁻ in ee", "#b44d17", "s"),
        ):
            h = np.array(a[mode]["counts"])
            fraction = h / h.sum()
            ax.errorbar(
                centers,
                fraction / np.diff(edges),
                np.sqrt(fraction * (1 - fraction) / h.sum()) / np.diff(edges),
                fmt=marker,
                color=color,
                markersize=3.1,
                label=name,
                capsize=2,
            )
        x = np.linspace(-1, 1)
        ax.axhline(0.5, color="#667", lw=1, ls="--", label="Uniform")
        ax.plot(x, 0.375 * (1 + x * x), color="#667", lw=1, ls=":", label="1 + cos²θ*")
        ax.set(xlim=(-1, 1), xlabel="cos θ*", title=label)
        ax.grid(axis="y", alpha=0.2)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    axs[0].set_ylabel("Normalized density")
    handles, labels = axs[0].get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="upper center",
        ncol=4,
        frameon=False,
        bbox_to_anchor=(0.5, 0.91),
    )
    fig.suptitle(
        "Original Υ(1S) decay angle relative to the virtual photon", fontsize=14
    )
    fig.tight_layout(rect=(0, 0, 1, 0.8))
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=160, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("audit", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    plot(args.audit, args.out)
