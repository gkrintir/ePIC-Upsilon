"""Cross-check the W response in the likelihood and replay the independent continuum fit."""
import json

import numpy as np

from analysis.scripts.background.w_closure import DATA, fold_mass_shapes, run
from analysis.scripts.background.w_mass_fit import fit_mixture


def test_response_handles_migration_and_feed():
    template = np.tile(np.eye(4), (2, 1, 1))
    response = dict(response_reco_by_truth=[[.2, .1], [.03, .4]],
                    train_window_fraction=[.5, .8], feed_in_expected=[1., 2.],
                    pb_per_truth_event=[5., 2.])
    design, offset = fold_mass_shapes(template, response)
    # 10 and 20 fiducial decays give broad 1S yields of
    # (2+2+1)/0.5 and (0.3+8+2)/0.8.
    pars = np.array([50., 40., 3., 7., 22., 4., 1., 16.])
    expected = np.array([[10., 3., 7., 22.], [12.875, 4., 1., 16.]])
    np.testing.assert_allclose(design @ pars + offset, expected.ravel())
    best, _ = fit_mixture(expected.ravel(), design, offset=offset)
    np.testing.assert_allclose(best, pars, rtol=1e-5)


def test_reproduce_independent_files():
    def paths(prefix):
        return [DATA / f"{prefix}_9x275-hiacc_{h}.json" for h in ("hminus", "hplus")]

    actual = run(DATA / "w_signal_9x275.json", DATA / "w_9x275-hiacc_1s_response.json",
                 paths("w"), paths("w_validation"), toys=2, bootstrap=2, seed=20261211)
    saved = json.loads((DATA / "w_closure_9x275.json").read_text())
    assert actual["inputs_sha256"] == saved["inputs_sha256"]
    assert actual["detector_streams"] == saved["detector_streams"]
    for sample, fit in actual["fitted_spectra"].items():
        for key in ("native_1S_pb", "upper_W_interval_pb"):
            np.testing.assert_allclose(fit[key], saved["fitted_spectra"][sample][key], rtol=1e-4, atol=.002)
    for label, window in actual["exact_window"].items():
        np.testing.assert_allclose(window["all_as_1S_pb"], saved["exact_window"][label]["all_as_1S_pb"])
        np.testing.assert_allclose(window["known_components_subtracted_pb"], saved["reference_signal_only_pb"])
