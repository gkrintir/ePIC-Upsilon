#!/usr/bin/env python3
"""Build the five native 1S W-response bins and verify the original signal-only projection."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO))
from analysis.scripts.reoptimization.data import observable_cross_section_scaling
from analysis.scripts.reoptimization.inference import poisson_unfold


def unfold_window_counts(model, counts):
    """Apply the original narrow-window extraction to yields in reconstructed W."""
    fit = poisson_unfold(model["response_reco_by_truth"], counts, model["feed_in_expected"],
                         model["heldout_truth_expected"])
    if fit["truth"] is None:
        raise ValueError(f"Native W extraction failed: {fit['status']}")
    return np.asarray(fit["truth"]) * model["pb_per_truth_event"]


def build_response(signal, config, paper):
    edges = np.asarray(signal["w_edges_GeV"])
    state = signal["states"]["1S"]
    lumi = signal["luminosity_fb_inv"]
    if (signal["selection"] != "proton-tagged" or signal["setting"] != "9x275-hiacc"
            or not np.array_equal(edges, [20., 50., 55., 60., 65., 100.])
            or lumi != config["target_lumi_invfb"] or state["train_fraction"] != config["train_fraction"]
            or state["split_seed"] != config["seed"]):
        raise ValueError("Signal histograms differ from the native 1S W analysis configuration")
    hist = state["w_response_histograms"]
    split_yields = {}
    for part, fraction in (("train", state["train_fraction"]), ("heldout", 1. - state["train_fraction"])):
        raw = hist[part]
        truth, matched, feed, reco = (np.asarray(raw[k]) for k in
                                      ("truth_raw", "matched_raw", "feed_in_raw", "reco_narrow_raw"))
        n = len(edges) - 1
        if (truth.shape != (n,) or matched.shape != (n, n) or feed.shape != (n,) or reco.shape != (n,)
                or any(np.any(a < 0) or not np.issubdtype(a.dtype, np.integer)
                       for a in (truth, matched, feed, reco)) or np.any(truth == 0)
                or np.any(matched.sum(axis=0) > truth)
                or not np.array_equal(matched.sum(axis=1) + feed, reco)):
            raise ValueError(f"Inconsistent {part} response counts")
        weight = state["event_weight"] / fraction
        if not np.allclose(reco * weight, state[part]["window_expected"], rtol=1e-10, atol=1e-12):
            raise ValueError(f"{part} response differs from the narrow-window mass selection")
        split_yields[part] = (truth * weight, reco * weight, feed * weight)

    train = hist["train"]
    response = np.asarray(train["matched_raw"]) / train["truth_raw"]
    train_truth, train_narrow, train_feed = split_yields["train"]
    heldout_truth, heldout_narrow, _ = split_yields["heldout"]
    train_broad = np.asarray(state["train"]["mass_expected"]).sum(axis=1)
    if np.any((train_broad <= 0) | (train_narrow <= 0) | (train_narrow > train_broad)):
        raise ValueError("Invalid training narrow-to-broad-window fraction")
    state_config = config["states"]["1S"]
    scale = observable_cross_section_scaling(config, state_config, "w", edges)
    flux = np.asarray(scale["bin_flux"])
    half_width = config["reco_mass_window_sigma"] * state_config["sigma"]
    result = dict(w_edges_GeV=edges.tolist(), luminosity_fb_inv=lumi,
                  mass_window_GeV=[state_config["mass"] - half_width, state_config["mass"] + half_width],
                  tuple_sha256=state["tuple_sha256"], response_reco_by_truth=response.tolist(),
                  efficiency_by_truth=response.sum(axis=0).tolist(), feed_in_expected=train_feed.tolist(),
                  pb_per_truth_event=scale["factors"], integrated_photon_flux=scale["bin_flux"],
                  br_ee=state_config["br_ee"], train_window_fraction=(train_narrow / train_broad).tolist(),
                  train_truth_expected=train_truth.tolist(), heldout_truth_expected=heldout_truth.tolist(),
                  native_heldout_window_expected=heldout_narrow.tolist(),
                  response_definition="Training matched 1S narrow-window counts by reconstructed W / generated fiducial counts by true W.",
                  feed_in_definition="Training reconstructed narrow-window counts from outside the native W range, scaled to the target luminosity.")
    native = unfold_window_counts(result, heldout_narrow)
    points = [p for p in paper["spectra"] if p["state"] == "1S" and p["quantity"] == "W"]
    display = [points[0]["bin_low"], *(p["bin_high"] for p in points)]
    if display != [20., 50., 65., 100.] or any(a["bin_high"] != b["bin_low"] for a, b in zip(points, points[1:])):
        raise ValueError("Archived W display bins do not match the native extraction")
    averaging = np.zeros((len(points), len(flux)))
    for i, point in enumerate(points):
        keep = (edges[:-1] >= point["bin_low"]) & (edges[1:] <= point["bin_high"])
        averaging[i, keep] = flux[keep] / flux[keep].sum()
    published = [p["central"] for p in points]
    displayed = averaging @ native
    if not np.allclose(displayed, published, rtol=1e-8, atol=1e-10):
        raise ValueError("Response does not reproduce the archived signal-only central points")
    result.update(native_signal_only_pb=native.tolist(), display_edges_GeV=display,
                  display_flux_weights=averaging.tolist(), display_signal_only_pb=displayed.tolist(),
                  paper_signal_only_pb=published, paper_status=[p["status"] for p in points])
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--signal", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    config = json.loads((REPO / "analysis/config/reoptimization_9x275_wy.json").read_text())
    paper = json.loads((REPO / "docs/data/paper.json").read_text())
    result = build_response(json.loads(args.signal.read_text()), config, paper)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
