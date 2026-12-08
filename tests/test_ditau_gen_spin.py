"""Independent Lorentz-boost and exact random-pairing cross-checks."""

from itertools import permutations

import awkward as ak
import numpy as np
import pytest

from extensions.ditau.gen_spin import helicity_cos, select, summarize


def boost(v, beta):
    p, e = v[:3], v[3]
    b2 = beta @ beta
    gamma = 1 / np.sqrt(1 - b2)
    d = p @ beta
    return np.r_[p + ((gamma - 1) * d / b2 + gamma * e) * beta, gamma * (e + d)]


def decay(c, sign):
    mass, mpi = 1.77686, 0.13957
    pstar = (mass**2 - mpi**2) / (2 * mass)
    estar = np.sqrt(pstar**2 + mpi**2)
    # In the pair rest frame the negative tau travels along +z, the positive along −z.
    axis = np.array([0.0, 0.0, float(sign)])
    rest_pi = np.r_[pstar * np.array([np.sqrt(1 - c * c), 0.0, sign * c]), estar]
    rest_tau = np.array([0.0, 0.0, 0.0, mass])
    velocity = 0.79 * axis
    # Common boost with a transverse component to a different laboratory frame.
    lab = np.array([-0.23, 0.31, 0.48])
    return [
        boost(boost(q, velocity), lab) for q in (rest_tau, rest_pi, rest_tau - rest_pi)
    ]


def graph(wrong_nu=False, radiative=False):
    a, pa, na = decay(0.75, +1)
    b, pb, nb = decay(-0.40, -1)
    rows = [a, b, pa, na, pb, nb]
    pid = [15, -15, -211, 16, 211, 16 if wrong_nu else -16]
    ls = [-1, -1, 1, 2, -2, -2, -3, -3]
    rs = [1, 2, -2, -3, 3, 4, 5, 6]
    if radiative:
        rows.append(np.array([0.1, 0.0, 0.0, 0.1]))
        pid.append(22)
        ls.append(-2)
        rs.append(7)
    d = dict(
        pid=pid,
        status=[2, 2] + [1] * (len(rows) - 2),
        vertex=[0.0, 0.0, 0.0],
        links1=ls,
        links2=rs,
    )
    d.update({f"p{i+1}": v for i, v in enumerate(np.asarray(rows).T.tolist())})
    return d


def test_signed_two_body_decays_and_frame():
    events = [graph(), graph(wrong_nu=True), graph(radiative=True)]
    batch = {key: ak.Array([e[key] for e in events]) for key in events[0]}
    angles, ref = select(batch)
    np.testing.assert_allclose(angles, [[0.75, -0.4]], rtol=1e-12, atol=1e-13)
    beta = 0.79
    assert ref[0] == pytest.approx((1 + beta**2) / (3 - beta**2) / 9)


def test_degenerate_axis_raises():
    tau = np.array([[0.0, 0.0, 0.0, 2.0]])
    pion = np.array([[0.1, 0.0, 0.0, 0.2]])
    with pytest.raises(ValueError, match="undefined"):
        helicity_cos(pion, tau, 2 * tau)


def test_exact_stratified_permutation_null():
    a = np.array([[-0.7, 0.1], [0.5, 0.9], [0.6, -0.2]])
    b = np.array([[-0.11, -0.4], [0.76, 0.2], [0.35, 0.7], [0.32, -0.8]])
    xy = np.concatenate([a, b])
    s = summarize([a, b], [np.zeros(3), np.zeros(4)])
    prod = xy[:, 0] * xy[:, 1]
    assert s["mean_product"]["value"] == pytest.approx(prod.mean())
    assert s["mean_product"]["se"] == pytest.approx(prod.std(ddof=1) / np.sqrt(len(xy)))
    assert s["covariance"]["value"] == pytest.approx(np.cov(xy.T, bias=True)[0, 1])
    assert s["correlation"]["value"] == pytest.approx(np.corrcoef(xy.T)[0, 1])
    null = [
        (a[:, 0] @ p + b[:, 0] @ q) / len(xy)
        for p in permutations(a[:, 1])
        for q in permutations(b[:, 1])
    ]
    assert s["factorized"]["expected_mean_product"] == pytest.approx(np.mean(null))
    assert s["factorized"]["random_pairing_sd"] == pytest.approx(np.std(null))
    assert np.sum(s["counts"]) == s["selected"] == 7


def test_checked_in_receipt_only_contains_anonymous_aggregates():
    import json
    from pathlib import Path

    receipt = (
        Path(__file__).resolve().parents[1]
        / "extensions/ditau/gen_validation/pion_spin.json"
    )
    text = receipt.read_text()
    assert ".root" not in text and "sha256" not in text and "entry" not in text
    for sample in json.loads(text)["samples"].values():
        runs = sample["runs"]
        assert len(runs) == 10
        assert [r["selected"] for r in runs] == sorted(r["selected"] for r in runs)
        assert all(
            set(r) == {"events", "selected", "cos_minus", "cos_plus", "mean_product"}
            for r in runs
        )
        assert sum(r["events"] for r in runs) == sample["events"]
        assert (
            sum(r["selected"] for r in runs)
            == sample["selected"]
            == np.sum(sample["counts"])
        )
