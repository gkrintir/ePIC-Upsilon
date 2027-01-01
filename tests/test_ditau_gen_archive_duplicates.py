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


def test_from_tree_supports_explicit_553_and_rejects_ambiguous_graphs():
    import awkward as ak
    from extensions.ditau.gen_archive_duplicates import from_tree

    class MockTree:
        def __init__(self, cols):
            self.cols = cols

        def arrays(self, keys, entry_start=0, entry_stop=None, how=dict):
            return {k: self.cols[k][entry_start:entry_stop] for k in keys}

    # Event 0: legacy direct gamma*p -> p' tau- tau+.
    # Event 1: Order-A gamma*p -> p' Upsilon(553) followed by Upsilon(553) -> tau- tau+ with identical kinematics.
    cols = {
        "particles.pid": ak.Array([
            [11, 2212, 22, 11, 2212, 15, -15],
            [11, 2212, 22, 11, 2212, 553, 15, -15],
        ]),
        "particles.status": ak.Array([
            [4, 4, 13, 1, 1, 2, 2],
            [4, 4, 13, 1, 1, 2, 2, 2],
        ]),
        "links1": ak.Array([
            [1, -1, -1, 3, 2, -2, -2, -2],
            [1, -1, -1, 3, 2, -2, -2, 6, -3, -3],
        ]),
        "links2": ak.Array([
            [-1, 3, 4, -2, -2, 5, 6, 7],
            [-1, 3, 4, -2, -2, 5, 6, -3, 7, 8],
        ]),
        "vertices.position.m_v1": ak.Array([[0.0, 0.0], [0.0, 0.0, 0.1]]),
        "momentum_unit": ak.Array([1, 1]),
        "particles.momentum.m_v1": ak.Array([
            [0.0, -6.8, -0.2, 0.2, -6.0, -0.4, -0.6],
            [0.0, -6.8, -0.2, 0.2, -6.0, -1.0, -0.4, -0.6],
        ]),
        "particles.momentum.m_v2": ak.Array([
            [0.0, 0.0, 0.0, 0.0, 0.0, 1.5, -1.5],
            [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.5, -1.5],
        ]),
        "particles.momentum.m_v3": ak.Array([
            [-9.0, 275.0, -2.0, -7.0, 267.0, 3.0, 3.0],
            [-9.0, 275.0, -2.0, -7.0, 267.0, 6.0, 3.0, 3.0],
        ]),
        "particles.momentum.m_v4": ak.Array([
            [9.0, 275.086, 2.01, 7.003, 267.069, 5.6, 5.6],
            [9.0, 275.086, 2.01, 7.003, 267.069, 11.2, 5.6, 5.6],
        ]),
    }
    grams = from_tree(MockTree(cols), 0, 2)
    assert grams.shape[0] == 2
    assert np.allclose(grams[0], grams[1], rtol=0, atol=1e-12)

    # Undecayed 553 (missing V-3 link) must raise ValueError.
    bad_undecayed = dict(cols)
    bad_undecayed["links1"] = ak.Array([[1, -1, -1, 3, 2, -2, -2]])
    bad_undecayed["links2"] = ak.Array([[-1, 3, 4, -2, -2, 5, 6]])
    for k in (
        "particles.pid",
        "particles.status",
        "vertices.position.m_v1",
        "momentum_unit",
        "particles.momentum.m_v1",
        "particles.momentum.m_v2",
        "particles.momentum.m_v3",
        "particles.momentum.m_v4",
    ):
        bad_undecayed[k] = cols[k][1:2]
    with pytest.raises(ValueError, match="Upsilon"):
        from_tree(MockTree(bad_undecayed), 0, 1)

    # Duplicate 553 or simultaneous direct tau + 553 at V-2 must also raise ValueError.
    for extra_pid in (553, 15):
        bad_mixed = {k: cols[k][1:2] for k in cols}
        bad_mixed["particles.pid"] = ak.Array([[11, 2212, 22, 11, 2212, 553, 15, -15, extra_pid]])
        bad_mixed["particles.status"] = ak.Array([[4, 4, 13, 1, 1, 2, 2, 2, 2]])
        bad_mixed["links1"] = ak.Array([[1, -1, -1, 3, 2, -2, -2, 6, -3, -3, -2]])
        bad_mixed["links2"] = ak.Array([[-1, 3, 4, -2, -2, 5, 6, -3, 7, 8, 9]])
        for m in range(1, 5):
            key = f"particles.momentum.m_v{m}"
            bad_mixed[key] = ak.Array([list(cols[key][1]) + [1.0]])
        with pytest.raises(ValueError, match="ambiguous"):
            from_tree(MockTree(bad_mixed), 0, 1)

