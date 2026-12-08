"""Aggregate tests use synthetic events only."""

import numpy as np
import pytest

from extensions.ditau.gen_archive_duplicates import count_pairs, gram, PROD, EXTRA


def test_production_reuse_even_when_tau_direction_changes():
    # The last event has rotated and reflected transverse tau decay momenta
    # relative to the production plane, keeping its pair sum unchanged.
    vec = np.asarray(
        [
            [0.0, 0.0, -5.0, 5.0],
            [0.0, 0.0, 100.0, 101.0],
            [1.0, 0.0, -2.0, 2.5],
            [-1.0, 0.0, 97.0, 98.0],
            [2.0, 0.0, 0.0, 4.0],
            [-2.0, 0.0, 0.0, 4.0],
        ]
    )
    new = vec.copy()
    new[-2:, :2] = [[0.56, 1.92], [-0.56, -1.92]]
    # The reversed x axis is a global reflection; the original Gram is identical.
    reflected = vec.copy()
    reflected[:, 0] *= -1
    signatures = np.vstack(
        [gram(*(a.reshape(6, 1, 4))) for a in [vec, reflected, new, vec]]
    )
    got = count_pairs(signatures, [0, 1, 0, 0])  # shuffled run ordering
    assert got["possible_within_run_pairs"] == got["possible_between_run_pairs"] == 3
    assert got["matches"]["production"] == {
        "within_run_pairs": 3,
        "between_run_pairs": 3,
    }
    assert got["matches"]["production_and_tau_pair"] == {
        "within_run_pairs": 1,
        "between_run_pairs": 2,
    }


def test_exhaustive_comparison_at_bin_boundaries_and_other_components():
    sig = np.zeros((5, len(PROD) + len(EXTRA)))
    sig[:, 0] = [1.049, 1.051, 1.205, 1.049, 1.051]
    sig[3, 1] = 1.0
    sig[4, -1] = 1.0
    res = count_pairs(sig, [0, 1, 1, 1, 2], tol=0.01)["matches"]
    assert res["production"] == {"within_run_pairs": 0, "between_run_pairs": 3}
    assert res["production_and_tau_pair"] == {
        "within_run_pairs": 0,
        "between_run_pairs": 1,
    }
    with pytest.raises(ValueError):
        count_pairs(sig, [0] * 4)


def test_counts_against_brute_force_including_tolerance_edge():
    rng = np.random.default_rng(123)
    sig = np.zeros((40, len(PROD) + len(EXTRA)))
    sig[:, [0, -1]] = rng.integers(-2, 3, (40, 2)) * 0.125
    runs = rng.integers(0, 3, 40)
    res = count_pairs(sig, runs, 0.125)["matches"]
    for key, ncol in [
        ("production", len(PROD)),
        ("production_and_tau_pair", sig.shape[1]),
    ]:
        within, between = 0, 0
        for j in range(len(sig)):
            for i in range(j):
                if np.all(np.abs(sig[i, :ncol] - sig[j, :ncol]) <= 0.125):
                    within += int(runs[i] == runs[j])
                    between += int(runs[i] != runs[j])
        assert res[key] == {"within_run_pairs": within, "between_run_pairs": between}
