"""Plot the track-level validation from the saved count table."""
import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt


def plot(csv_path, out):
    with Path(csv_path).open() as stream:
        rows = list(csv.DictReader(stream))
    samples = [("exclusive-Upsilon1S-Ditau", "9 × 130 ep", "#104d83"),
               ("exclusive-Upsilon1S-hiacc-Ditau", "9 × 275 high acceptance", "#c15a12"),
               ("exclusive-Upsilon1S-hidiv-Ditau", "9 × 275 high divergence", "#20806d")]
    fig, axs = plt.subplots(2, 2, figsize=(10.6, 6.5), sharey=True)
    for j, axis in enumerate(("p", "eta")):
        field = "truth_p_GeV" if axis == "p" else "truth_eta"
        subset = [r for r in rows if r["axis"] == axis and int(r["unique_accepted"]) >= 20]
        bins = sorted({r[field] for r in subset}, key=lambda x: float(x[1:].split(",")[0]))
        for i, species in enumerate(("mu", "pi")):
            ax = axs[i,j]
            for isamp, (tag, name, color) in enumerate(samples):
                sel = [r for r in subset if r["sample"] == tag and r["species"] == species]
                ax.errorbar([bins.index(r[field])+.12*(isamp-1) for r in sel],
                            [100*float(r["rate_given_accepted"]) for r in sel],
                            [100*float(r["se_given_accepted"]) for r in sel],
                            linestyle="none", marker=("o","s","^")[isamp], markersize=4, capsize=2,
                            color=color, label=name)
            ax.set_xticks(range(len(bins)), [b.replace("inf","∞") for b in bins], fontsize=8)
            ax.set_ylim(-4,104)
            ax.set_xlabel("Generated momentum (GeV)" if axis == "p" else "Generated pseudorapidity")
            if j == 0:
                ax.set_ylabel(("μ tagged as μ" if i == 0 else "π tagged as μ")+" (%)")
            ax.grid(axis="y", alpha=.22)
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
    fig.suptitle("Low-deposit muon hypothesis in exclusive Υ(1S) → ττ", fontsize=15)
    h,l = axs[0,0].get_legend_handles_labels()
    fig.legend(h,l,ncol=3,loc="upper center",bbox_to_anchor=(.5,.93),frameon=False)
    fig.text(.5,.845,"Per uniquely linked, accepted track · 10,000 generated events per optics",
             ha="center", color="#444444", fontsize=9)
    fig.tight_layout(rect=(.01,.025,.995,.86))
    fig.savefig(out,dpi=160,bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    plot(args.csv, args.out)
