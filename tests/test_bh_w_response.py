"""Rebuild the W response from training counts and verify independent narrow-window yields."""
import json

import numpy as np
import pytest

from analysis.scripts.background.w_response import REPO, build_response, unfold_window_counts


def test_native_five_bin_response_and_flux_rebin():
    def read(path):
        return json.loads((REPO/path).read_text())

    signal = read("analysis/data/bh_pilot/w_signal_9x275.json")
    model = build_response(signal, read("analysis/config/reoptimization_9x275_wy.json"),
                           read("docs/data/paper.json"))
    saved = read("analysis/data/bh_pilot/w_9x275-hiacc_1s_response.json")
    for key in ("response_reco_by_truth", "feed_in_expected", "pb_per_truth_event", "train_window_fraction",
                "native_heldout_window_expected", "native_signal_only_pb", "display_flux_weights"):
        np.testing.assert_allclose(model[key], saved[key], rtol=1e-10)
    np.testing.assert_allclose(model["display_signal_only_pb"],
                               [63.46946561481764, 117.2490588039466, 161.01360227020595], rtol=1e-8)
    shifted = np.asarray(model["native_heldout_window_expected"]) + [0, 0, 0, 1, 0]
    change = unfold_window_counts(model, shifted)[-1] - model["native_signal_only_pb"][-1]
    assert change == pytest.approx(-0.61566, abs=2e-5)
