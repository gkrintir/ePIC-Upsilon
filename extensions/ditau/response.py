"""Streaming generator/detector comparisons. No response inversion is applied."""
from bisect import bisect_right
import math


W_EDGES = (0, 10.4, 12, 15, 20, 25, 35, 50, 75, 100, 150)
MASS_EDGES = tuple(i / 4 for i in range(49))
T_EDGES = (0, .02, .05, .1, .2, .3, .5, .75, 1, 1.5, 2, 3, 5)
Q2_EDGES = (0, .0001, .001, .003, .01, .03, .1, .3, 1, 3, 10)
# Signed invariant mass squared. Retain negative reconstructed values.
MX2_EDGES = (-100, -50, -25, -10, 0, 10, 25, 50, 65, 75, 80, 85, 90, 95, 100, 115, 150, 200, 300)


def n_bins(edges):
    """Include a separate underflow and overflow."""
    return len(edges) + 1


def hist(edges):
    return {"edges": list(edges), "counts_with_flow": [0] * n_bins(edges), "missing": 0}


def bin_number(v, edges):
    if v is None:
        return None
    if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v):
        raise ValueError(f"invalid physical observable {v!r}")
    return bisect_right(edges, v)


def fill(h, v):
    idx = bin_number(v, h["edges"])
    if idx is None:
        h["missing"] += 1
    else:
        h["counts_with_flow"][idx] += 1


def response(edges):
    """One row per truth bin and one column per reco bin, with flows on both axes."""
    return {"edges": list(edges), "counts_with_flow": [[0] * n_bins(edges) for _ in range(n_bins(edges))],
            "availability": {"both": 0, "truth_only": 0, "detector_only": 0, "neither": 0}}


def fill2(h, truth, detector):
    i, j = bin_number(truth, h["edges"]), bin_number(detector, h["edges"])
    if i is None and j is None:
        k = "neither"
    elif i is None:
        k = "detector_only"
    elif j is None:
        k = "truth_only"
    else:
        k = "both"
        h["counts_with_flow"][i][j] += 1
    h["availability"][k] += 1


PT_INV_EDGES = (0, .1, .25, .5, .75, 1, 1.5, 2, 3, 4, 5, 7, 10, 15)
M2_INV_EDGES = (-80, -40, -20, -10, -5, -2, 0, 2, 5, 10, 15, 20, 30, 40, 60, 80)
INV_MODE = {
    "tagged_pt_GeV": ("truth_pt", "tagged_missing_pt", PT_INV_EDGES, [i / 4 for i in range(-40, 41)]),
    "pf_pt_GeV": ("truth_pt", "pf_missing_pt", PT_INV_EDGES, [i / 4 for i in range(-40, 41)]),
    "tagged_mass2_GeV2": ("truth_mass2", "tagged_missing_mass2", M2_INV_EDGES, list(range(-100, 105, 5))),
    "pf_mass2_GeV2": ("truth_mass2", "pf_missing_mass2", M2_INV_EDGES, list(range(-100, 105, 5))),
}


def create_invisible(channels):
    """Fixed-size residual histograms and acceptance in each true channel."""
    out = {key: {"response": response(edges), "residual": hist(res_edges),
                  "by_true_channel": {c: {"generated": 0, "truth_available": 0, "reco_available": 0,
                                          "residual": hist(res_edges)} for c in channels}}
            for key, (_, _, edges, res_edges) in INV_MODE.items()}
    out["common_pt"] = {c: {method: {"n": 0, "sum_delta": 0., "sum_abs_delta": 0., "sum_delta2": 0.}
                             for method in ("tagged", "pf")} for c in (*channels, "all")}
    return out


def consume_invisible(histograms, event, true_channel):
    inv = event.get("invisible") or {}
    truth_pt, tagged_pt, pf_pt = (inv.get(k) for k in ("truth_pt","tagged_missing_pt","pf_missing_pt"))
    if all(x is not None for x in (truth_pt, tagged_pt, pf_pt)):
        for c in (true_channel, "all"):
            for method, val in (("tagged", tagged_pt), ("pf", pf_pt)):
                res = val - truth_pt
                stats = histograms["common_pt"][c][method]
                stats["n"] += 1
                stats["sum_delta"] += res
                stats["sum_abs_delta"] += abs(res)
                stats["sum_delta2"] += res*res
    for key, (tkey, rkey, _, _) in INV_MODE.items():
        data = histograms[key]
        t, r = inv.get(tkey), inv.get(rkey)
        fill2(data["response"], t, r)
        delta = r - t if t is not None and r is not None else None
        fill(data["residual"], delta)
        by_channel = data["by_true_channel"][true_channel]
        by_channel["generated"] += 1
        by_channel["truth_available"] += int(t is not None)
        by_channel["reco_available"] += int(r is not None)
        fill(by_channel["residual"], delta)


def plot_invisible(responses, plt, dest, title):
    import numpy as np
    fig, axes = plt.subplots(2, 4, figsize=(16, 7), constrained_layout=True)
    cols = (("tagged_pt_GeV", "Tagged transverse imbalance [GeV]", "neutrino sum pT [GeV]"),
            ("pf_pt_GeV", "PF transverse imbalance [GeV]", "neutrino sum pT [GeV]"),
            ("tagged_mass2_GeV2", "Tagged missing mass² [GeV²]", "neutrino sum mass² [GeV²]"),
            ("pf_mass2_GeV2", "PF missing mass² [GeV²]", "neutrino sum mass² [GeV²]"))
    for i, (key, ylab, xlab) in enumerate(cols):
        ax, axr = axes[:,i]
        data = responses[key]
        res, raw = data["response"], data["residual"]
        edges = res["edges"]
        arr = np.array(res["counts_with_flow"])[1:-1,1:-1]
        im = ax.pcolormesh(edges, edges, arr.T, vmin=0, vmax=max(1, int(arr.max())), cmap="Blues")
        fig.colorbar(im, ax=ax, label="MC events / bin")
        ax.plot([edges[0], edges[-1]], [edges[0], edges[-1]], color="#b15d15", ls=":")
        ax.set_xlabel("Generated "+xlab); ax.set_ylabel(ylab)
        ax.set_title(f"{res['availability']['both']:,} paired, {int(arr.sum()):,} shown")
        axr.stairs(raw["counts_with_flow"][1:-1], raw["edges"])
        axr.set_xlabel("Reconstructed − generated ["+("GeV²" if key.endswith("GeV2") else "GeV")+"]")
        axr.set_ylabel("MC events / bin"); axr.set_title("Residual")
    fig.suptitle(title + " • invisible system")
    fig.savefig(dest / "invisible.png", dpi=150); plt.close(fig)


def create():
    return {"W_GeV": response(W_EDGES), "abs_t_GeV2": response(T_EDGES),
            "Q2_GeV2": response(Q2_EDGES), "visible_mass_GeV": response(MASS_EDGES),
            "visible_mass_residual_GeV": hist([i / 4 for i in range(-32, 33)]),
            "axis_matched_visible_mass_residual_GeV": hist([i / 4 for i in range(-32, 33)]),
            "double_tag_MX2_GeV2": hist(MX2_EDGES)}


def consume(h, event):
    """Every input event enters the availability counters of every raw response."""
    gen = event["kinematics"]
    det = event.get("detector_kinematics") or {}
    for field, k in (("W", "W_GeV"), ("abs_t", "abs_t_GeV2"), ("Q2", "Q2_GeV2")):
        fill2(h[k], gen.get(field), det.get(field))
    t, r = event["truth"]["mass_visible"], event["reco"]["mass_visible"]
    fill2(h["visible_mass_GeV"], t, r)
    residual = r - t if r is not None and t is not None else None
    fill(h["visible_mass_residual_GeV"], residual)
    fill(h["axis_matched_visible_mass_residual_GeV"], residual if event["matched"] is True else None)
    fill(h["double_tag_MX2_GeV2"], det.get("missing_mass2"))


def plot(h, plt, dest, title):
    import numpy as np
    fig, axes = plt.subplots(2, 3, figsize=(13, 8), constrained_layout=True)
    for ax, (field, label) in zip(axes.flat, (
            ("W_GeV", "W [GeV]"), ("abs_t_GeV2", "|t| [GeV²]"),
            ("Q2_GeV2", "Q² [GeV²]"), ("visible_mass_GeV", "visible mass [GeV]"))):
        info = h[field]
        edges = info["edges"]
        matrix = np.array(info["counts_with_flow"])[1:-1,1:-1]
        image = ax.pcolormesh(edges, edges, matrix.T, shading="flat", cmap="Blues", vmin=0,
                              vmax=max(1,int(matrix.max())))
        fig.colorbar(image, ax=ax, label="MC events / bin")
        if field in ("Q2_GeV2", "abs_t_GeV2"):
            for axis in (ax.set_xscale, ax.set_yscale):
                axis("symlog", linthresh=edges[1])
        ax.plot([edges[0],edges[-1]], [edges[0],edges[-1]], linestyle=":", color="#b15d15", linewidth=1)
        ax.set_xlabel(f"Generated {label}"); ax.set_ylabel(f"Reconstructed {label}")
        ax.set_title(f"{info['availability']['both']:,} paired, {int(matrix.sum()):,} shown")
    ax = axes.flat[4]
    for key, label, style in (("visible_mass_residual_GeV", "all pairs", "-"),
                              ("axis_matched_visible_mass_residual_GeV", "matched axes", "--")):
        v = h[key]
        ax.stairs(v["counts_with_flow"][1:-1], v["edges"], label=label, linestyle=style)
    ax.set_xlabel("Reconstructed − generated visible mass [GeV]"); ax.set_ylabel("MC events / bin")
    ax.set_title("Visible mass residual"); ax.legend(fontsize=8)
    ax = axes.flat[5]
    v = h["double_tag_MX2_GeV2"]
    ax.stairs(v["counts_with_flow"][1:-1], v["edges"])
    ax.set_xlabel("Missing mass² from tagged e′ and p′ [GeV²]"); ax.set_ylabel("MC events / bin")
    ax.set_title(f"{sum(v['counts_with_flow']):,} double tags, {v['missing']:,} missing")
    fig.suptitle(title)
    fig.savefig(dest / "kinematics.png", dpi=150); plt.close(fig)


def finish_invisible(h):
    """Summarize the tagged and PF methods on exactly the same eligible events."""
    for methods in h["common_pt"].values():
        for stats in methods.values():
            n = stats["n"]
            stats.update(mean_residual_GeV=stats["sum_delta"]/n if n else None,
                         mean_absolute_residual_GeV=stats["sum_abs_delta"]/n if n else None,
                         rms_residual_GeV=math.sqrt(stats["sum_delta2"]/n) if n else None)
