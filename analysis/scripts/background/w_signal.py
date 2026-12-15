#!/usr/bin/env python3
"""Build independent signal mass shapes and 1S response counts in reconstructed W bins."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
import uproot

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO))
from analysis.scripts.validation.plot_latest_sample_performance import selection_masks
from analysis.scripts.reoptimization.data import STATE_DEFAULTS, TRUTH_BLOCK, _available_truth
from analysis.workflow.proton_selection import PROTON_BRANCHES, proton_selection_metadata, proton_tag_mask
from production.bh_template import selection_bins

W_EDGES = (20., 50., 55., 60., 65., 100.)
MASS_EDGES = np.linspace(8., 12., 81)
BRANCHES = (*TRUTH_BLOCK, "reco_W", "reco_mass", "sigma_epz", "reco_pT", *PROTON_BRANCHES)
CONFIG = REPO / "analysis/config/reoptimization_9x275_wy.json"
MANIFEST = REPO / "docs/data/paper-provenance.json"


def signal_histograms(arrays, state, config):
    """Replay the native split before cuts and retain the selected 8–12 GeV mass range."""
    if proton_selection_metadata()["mode"] != "required":
        raise ValueError("The W closure requires proton-tagged reconstruction")
    spec = config["states"][state]
    truth, broad = selection_masks(arrays, state, config["electron_energy"], spec["q2_max"],
                                  *config["w_range"], config["truth_mass_window"])
    valid_pt = np.isfinite(arrays["reco_pT"]) & (arrays["reco_pT"] >= 0)
    broad &= valid_pt
    available_truth = _available_truth(arrays)
    # Count any reconstructed candidates omitted by the original signal fiducial definition.
    bins = selection_bins(arrays["reco_mass"], arrays["reco_W"], arrays["sigma_epz"],
                          proton_tag_mask(arrays), "9x275-hiacc", "proton-tagged")
    candidates = (bins >= 0) & valid_pt
    if not np.array_equal(truth & candidates, broad):
        raise ValueError("BH and signal reconstructed selections disagree inside truth acceptance")
    mass, w, true_w = arrays["reco_mass"], arrays["reco_W"], arrays["true_W"]
    n = len(w)
    if n == 0:
        raise ValueError("Empty signal tuple")
    rate = spec["visible_xsec_fb"] * config["target_lumi_invfb"] / n
    split_seed = config["seed"] + list(STATE_DEFAULTS).index(state) * 1000003
    fraction = config["train_fraction"]
    train = np.random.default_rng(split_seed).random(n) < fraction

    def window(s):
        params = config["states"][s]
        return np.abs(mass - params["mass"]) <= config["reco_mass_window_sigma"] * params["sigma"]

    own_window, one_s_window = window(state), window("1S")
    output = dict(n_generated=n, n_truth_fiducial=int(truth.sum()), n_selected=int(broad.sum()),
                  split_seed=split_seed, train_fraction=fraction, event_weight=rate)
    in_w_range = (true_w >= W_EDGES[0]) & (true_w <= W_EDGES[-1])
    for key, subset, inclusion_probability in (("all", np.ones(n, bool), 1.),
                                              ("train", train, fraction), ("heldout", ~train, 1. - fraction)):
        weight = rate / inclusion_probability
        selected = subset & broad
        counts = np.histogram2d(w[selected], mass[selected], bins=(W_EDGES, MASS_EDGES))[0]
        narrow = selected & own_window
        own = np.histogram(w[narrow], bins=W_EDGES)[0]
        one_s = np.histogram(w[selected & one_s_window], bins=W_EDGES)[0]
        unfiducial = subset & candidates & ~truth
        missing_truth = unfiducial & ~available_truth
        output[key] = dict(mass_expected=(counts * weight).tolist(),
                           window_expected=(own * weight).tolist(),
                           in_1s_window_expected=(one_s * weight).tolist(),
                           excluded_from_truth_fiducial={})
        for label, mask in (("recorded_outside", unfiducial & ~missing_truth), ("missing_truth", missing_truth)):
            full_mass = np.histogram(w[mask], bins=W_EDGES)[0]
            near_peak = np.histogram(w[mask & one_s_window], bins=W_EDGES)[0]
            output[key]["excluded_from_truth_fiducial"][label] = {
                "broad_expected": (full_mass * weight).tolist(), "in_1s_window_expected": (near_peak * weight).tolist()}
        if state == "1S" and key != "all":
            truth_counts = np.histogram(true_w[subset & truth], bins=W_EDGES)[0]
            matched = np.histogram2d(w[narrow], true_w[narrow], bins=(W_EDGES, W_EDGES))[0]
            feed = np.histogram(w[narrow & ~in_w_range], bins=W_EDGES)[0]
            output.setdefault("w_response_histograms", {})[key] = {
                "truth_raw": truth_counts.tolist(), "matched_raw": matched.astype(int).tolist(),
                "feed_in_raw": feed.tolist(), "reco_narrow_raw": own.tolist()}
    return output


def read_signal(path, source, config):
    if path.stat().st_size != source["bytes"]:
        raise ValueError(f"Incorrect signal tuple size: {path}")
    checksum = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(4 * 1024 * 1024), b""):
            checksum.update(block)
    digest = checksum.hexdigest()
    if digest != source["sha256"]:
        raise ValueError(f"Tuple differs from rematched production manifest: {path}")
    state = source["state"]
    if config["states"][state]["visible_xsec_fb"] != source["visible_cross_section_fb"]:
        raise ValueError("Signal visible rate differs from tuple provenance")
    with uproot.open(path) as root:
        tree = root[config["tree"]]
        if tree.num_entries != source["generated_rows"] or root["h_EventCount"].values(flow=True).sum() != tree.num_entries:
            raise ValueError(f"Generated denominator differs from tuple entries: {path}")
        arrays = tree.arrays(BRANCHES, library="np")
        # The native W analysis converts scalar fields to float64 before applying cuts.
        arrays = {name: np.asarray(arrays[name], dtype=float) for name in BRANCHES}
    data = signal_histograms(arrays, state, config)
    data["tuple_sha256"] = digest
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", required=True, type=Path,
                        help="Directory containing 1S.root, 2S.root and 3S.root from the rematched manifest")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    config = json.loads(CONFIG.read_text())
    manifest = json.loads(MANIFEST.read_text())
    sources = [s for s in manifest["verified_inputs"] if s["beam"] == "9x275"]
    states = {s["state"]: read_signal(args.input_dir / (s["state"] + ".root"), s, config) for s in sources}
    reference = {s["state"]: int(s["n_selected_new"]) for s in manifest["selected_old_vs_rematched"]
                 if s["beam"] == "9x275" and s["category"] == "tagged"}
    if {s: data["n_selected"] for s, data in states.items()} != reference:
        raise ValueError("Integrated signal selection differs from the archived rematched tagged sample")
    result = dict(setting="9x275-hiacc", selection="proton-tagged",
                  luminosity_fb_inv=config["target_lumi_invfb"], w_edges_GeV=W_EDGES,
                  mass_edges_GeV=MASS_EDGES.tolist(), states=states,
                  truth_selection="Each designated signal satisfies the native true mass, W and state-specific Q² cuts.",
                  split_convention="Native row-level RNG split; each subset extrapolated to the full exposure.",
                  source_manifest=str(MANIFEST.relative_to(REPO)), config=str(CONFIG.relative_to(REPO)))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
