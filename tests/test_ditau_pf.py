from math import hypot, sqrt, sin

import pytest

from extensions.ditau.observables import CROSSING_ANGLE, MP
from extensions.ditau.pf import pf_balance


def p(x, y, z, q, energy, tag=False):
    return dict(px=x, py=y, pz=z, charge=q, energy=energy, is_tagger_electron=tag)


def event():
    electron = p(0., 0., -7., -1., 7., True)
    return dict(charged=[p(1., 0., 0., 1., 1.), electron],
                neutral=[p(0., 2., 0., 0., 2.)], tagger_electrons=[electron],
                recoil_protons=[p(-3., .1, 120., 1., hypot(3., .1, 120., MP))])


def test_double_tag_uses_crossing_and_counts_tagger_once():
    out = pf_balance(event(), 9, 130)
    assert out["status"] == "double_tag"
    assert out["central_visible_p4"] == (1., 2., 0., 3.)
    assert out["n_charged"] == 1 and out["n_neutral"] == 1
    assert out["missing_p4"][0] == pytest.approx(-sqrt(130**2-MP**2)*sin(CROSSING_ANGLE)+2)
    assert out["missing_pt"] == pytest.approx(hypot(out["missing_p4"][0], -2.1))


def test_overlap_undefined_and_negative_mass2_retained():
    e = event()
    e["charged"].append(p(-3.1, .1, 120., 1., 120.1))
    assert pf_balance(e, 9, 130)["status"] == "possible_tag_overlap"
    e = event()
    e["neutral"][0].update(px=40., energy=40.)
    assert pf_balance(e, 9, 130)["missing_mass2"] < 0


def test_ambiguous_missing_and_invalid_inputs():
    e = event()
    e["recoil_protons"] *= 2
    assert pf_balance(e, 9, 130)["missing_pt"] is None
    e["tagger_electrons"] = None
    assert pf_balance(e, 9, 130)["central_pt"] == pytest.approx(hypot(1., 2.))
    e["charged"][0]["energy"] = float("nan")
    assert pf_balance(e, 9, 130)["central_pt"] is None
