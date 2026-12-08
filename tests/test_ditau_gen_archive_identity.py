import awkward as ak
import numpy as np
import pytest
from extensions.ditau.gen_archive_identity import _fingerprints


def incoming():
    # Ordered e, gamma*, e', p, p', tau-, tau+, pi+, pi-. Two vertices join
    # incoming electron and proton to their appropriate hard-process daughters.
    d = {
        "particles.pid": ak.Array([[11, 22, 11, 2212, 2212, 15, -15, 211, -211]]),
        "particles.status": ak.Array([[4, 13, 1, 4, 1, 2, 2, 1, 1]]),
        "links1": ak.Array([[1, -1, -1, 2, 4, -2, -2, -2, 6, 7, -3, -4]]),
        "links2": ak.Array([[-1, 2, 3, -2, -2, 5, 6, 7, -3, -4, 8, 9]]),
    }
    for i, v in enumerate(
        (
            [0, 0, 0, 0, 0, 1, -1, 1, -1],
            [0] * 9,
            [-9, -1, -8, 130, 120, 5, 5, 2, 3],
            [9, 1, 8, 130.0034, 120.0037, 5.5, 5.5, 2.3, 3.2],
        ),
        1,
    ):
        d["particles.momentum.m_v" + str(i)] = ak.Array([v])
    return d


def test_invariant_fingerprints_keep_decay_difference_separate():
    d = incoming()
    _, _, _, coords, hard = _fingerprints(d)
    assert hard.tolist() == [True] * 7 + [False] * 2
    d["particles.momentum.m_v1"] = d["particles.momentum.m_v1"] + ak.Array(
        [[0] * 8 + [0.1]]
    )
    second = _fingerprints(d)[3]
    assert np.array_equal(coords[hard], second[hard])
    assert np.max(abs(coords[~hard] - second[~hard])) > 0.01


def test_duplicate_incoming_role_fails():
    d = incoming()
    d["particles.status"] = ak.Array([[4, 13, 4, 4, 1, 2, 2, 1, 1]])
    with pytest.raises(ValueError, match="Ambiguous"):
        _fingerprints(d)
