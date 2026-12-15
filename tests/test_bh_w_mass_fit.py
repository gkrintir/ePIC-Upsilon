"""Exercise signal recovery, Poisson profiling and independent training inputs."""
import numpy as np
import pytest

from analysis.scripts.background.w_mass_fit import (
    build_models, fit_mixture, poisson_deviance, profile_deviance, profile_interval,
    smooth_background,
)


def test_free_signal_and_continuum_recover_mixed_means():
    design = np.array([[.15, .45], [.7, .1], [.15, .45]])
    fixed = np.array([0., 1.5, 4.])
    injected = np.array([14., 55.])
    means = design @ injected + fixed
    best, dev = fit_mixture(means, design, offset=fixed)
    np.testing.assert_allclose(best, injected, rtol=1.e-5)
    assert abs(dev) < 1.e-8
    lo, hi = profile_interval(means, design, 0, best, fixed)
    assert 0 < lo < best[0] < hi
    for end in (lo, hi):
        assert profile_deviance(means, design, 0, end, best, fixed) == pytest.approx(dev + 1, abs=1.e-6)


def test_zero_signal_profile_and_unsupported_cells():
    m = np.eye(2)
    means = np.array([0., 7.])
    best, _ = fit_mixture(means, m)
    np.testing.assert_allclose(best, means, atol=1.e-6)
    np.testing.assert_allclose(profile_interval(means, m, 0), (0., .5), atol=1.e-6)
    with pytest.raises(ValueError, match="support"):
        fit_mixture([1., 3.], [[0.], [1.]])
    assert poisson_deviance([0., 1.], [0., 1.]) == 0


def test_background_conservation_and_distinct_signal_splits():
    edges = [8, 8.05, 8.1, 8.15]
    raw = np.array([[10., 0., 0.], [0., 0., 2.]])
    smoothed = smooth_background(raw, edges, .10)
    np.testing.assert_allclose(smoothed.sum(axis=1), raw.sum(axis=1))
    signal = {"w_edges_GeV": [20, 65, 100], "mass_edges_GeV": edges, "states": {}}
    for i, state in enumerate(("1S", "2S", "3S")):
        template = np.tile(np.eye(3)[i], (2, 1))
        heldout = 2 * np.roll(template, 1, axis=1)
        signal["states"][state] = {"train": {"mass_expected": template},
                                   "heldout": {"mass_expected": heldout}}
    shapes, means, injected = build_models(signal, raw)
    np.testing.assert_allclose(shapes[:, :, 0], [[1., 0., 0.], [1., 0., 0.]])
    np.testing.assert_allclose(means, smoothed + 2.)
    np.testing.assert_allclose(injected[:, -1], [10., 2.])
