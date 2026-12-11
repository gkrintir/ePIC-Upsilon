"""Preserve training/holdout weights, state leakage and the native signal fiducial gate."""
import json

import numpy as np

from analysis.scripts.background.w_signal import CONFIG, signal_histograms


def test_signal_split_conserves_yields_and_exact_narrow_window(monkeypatch):
    monkeypatch.delenv("YPSILON_PROTON_SELECTION", raising=False)
    cfg = json.loads(CONFIG.read_text())
    state = cfg["states"]["1S"]
    n = 12
    truth = np.full(n, 75.)
    truth[0] = 54.0
    truth[1] = 18.0
    rec_mass = np.full(n, state["mass"])
    # Both 9.618 and 9.620 occupy the same broad histogram bin, but only
    # the first is inside the original ±0.159 GeV narrow counting window.
    rec_mass[2:4] = [9.618, 9.620]
    arrays = dict(true_W=truth, true_mass=np.full(n, state["mass"]), true_Q2=np.full(n, .02),
                  true_pT=np.full(n, .2), true_t=np.full(n, .06), reco_W=np.full(n, 80.),
                  reco_mass=rec_mass, reco_pT=np.full(n, .2), sigma_epz=np.full(n, 18.),
                  reco_topology=np.ones(n), reco_tagged_proton_p=np.full(n, 274.))
    data = signal_histograms(arrays, "1S", cfg)
    unit = state["visible_xsec_fb"] * cfg["target_lumi_invfb"] / n
    all_ = data["all"]
    np.testing.assert_allclose(np.sum(all_["mass_expected"], axis=1), [0, 0, 0, 0, 11 * unit])
    np.testing.assert_allclose(all_["window_expected"], [0, 0, 0, 0, 10 * unit])
    np.testing.assert_allclose(all_["excluded_from_truth_fiducial"]["recorded_outside"]["broad_expected"],
                               [0, 0, 0, 0, unit])
    for key in ("mass_expected", "window_expected", "in_1s_window_expected"):
        combined = .5 * np.asarray(data["train"][key]) + .5 * np.asarray(data["heldout"][key])
        np.testing.assert_allclose(combined, all_[key])
    responses = data["w_response_histograms"]
    matrix = np.asarray(responses["train"]["matched_raw"]) + responses["heldout"]["matched_raw"]
    assert matrix[4, 1] == 1
    assert matrix[4, 4] == 9


def test_excited_state_leakage():
    cfg = json.loads(CONFIG.read_text())
    state = cfg["states"]["2S"]
    arrays = dict(true_W=[70., 70.], true_mass=[state["mass"]]*2, true_Q2=[.001, .001],
                  true_pT=[.4, .2], true_t=[.2, .06], reco_W=[72., 71.], reco_mass=[9.46, 10.02],
                  reco_pT=[.4, .2], sigma_epz=[18., 18.], reco_topology=[1., 2.],
                  reco_tagged_proton_p=[270., 270.])
    data = signal_histograms({k: np.array(v) for k, v in arrays.items()}, "2S", cfg)
    assert data["all"]["window_expected"][-1] == data["event_weight"]
    assert data["all"]["in_1s_window_expected"][-1] == data["event_weight"]
