from collections import Counter
import math

import pytest

from extensions.ditau import muon_pid as m
from extensions.ditau.reco import RecoConfig


def test_links_strict_one_to_one_and_diagnostics():
    # Exclusive links coexist with a split track, shared MC object and zero weight.
    rows = [(10,0,20,1,1.), (10,1,20,2,.9), (10,1,20,3,.1),
            (10,2,20,4,1.), (10,3,20,4,1.), (10,4,20,0,0.)]
    unique, ambiguous, d = m.unique_links(rows, 5, 5, 10, 20)
    assert unique == {1:0} and ambiguous == {2,3,4}
    assert d["reco_tracks_without_positive_link"] == 1
    assert d["reco_tracks_ambiguous"] == 3
    assert d["zero_weight_link_rows"] == 1


@pytest.mark.parametrize("bad", [(11,0,20,0,1.), (10,0,21,0,1.), (10,0,20,-1,1.),
                                  (10,2,20,0,1.), (10,0,20,0,float("nan"))])
def test_malformed_links_fail(bad):
    with pytest.raises(ValueError):
        m.unique_links([bad], 2, 2, 10, 20)


def test_pid_is_not_filled_from_truth_and_lost_daughters_remain():
    def obj(pdg, status, parents=(), charge=0):
        return dict(pdg=pdg, status=status, parents=parents, px=1., py=0., pz=0., mass=.14,
                    charge=charge)
    particles = [obj(553,2),obj(15,2,[0],-1),obj(-15,2,[0],1),obj(13,1,[1],-1),
                 obj(-14,1,[1]),obj(16,1,[1]),obj(211,1,[2],1),obj(-16,1,[2])]
    # Distinct original EDM source IDs guard against generator compaction errors.
    for i, particle in enumerate(particles):
        particle["source_index"] = i*2
    track = dict(px=1.,py=0.,pz=0.,charge=1,pdg=211,ecal=None,hcal=.04,is_tagger_electron=False)
    event = {"charged":[track], "particles":particles}
    acc, ok = m.account(event,{12:0},set(),RecoConfig())
    assert ok
    mu, pi = (acc[x, "all", "", ""] for x in ("mu", "pi"))
    assert mu["generated"] == mu["no_link"] == 1 and mu["tagged_mu"] == 0
    assert pi["tagged_mu"] == pi["unique_accepted"] == pi["generated"] == 1
    assert not pi["stored_mu"]
    acc, _ = m.account(event,{}, {12},RecoConfig())
    assert acc["pi","all","",""]["ambiguous_link"] == 1
    track["is_tagger_electron"] = True
    acc, _ = m.account(event,{12:0},set(),RecoConfig())
    assert acc["pi","all","",""]["unique_outside_acceptance"] == 1


def test_thresholds_and_rates():
    assert ("comparison_region", "[3,inf)", "[-1.01,0]") in list(m.bins(3., 0.))
    assert ("comparison_region", "[3,inf)", "[-1.01,0]") not in list(m.bins(2.99, -.5))
    assert m.rate(Counter(), "generated", 2) == ("", "")
    # Two event clusters: (1/1,0/1); ratio=1/2 with a cluster SE=1/2.
    r,e = m.rate(Counter(generated=2, tagged_mu=1, tag2=1, cross_generated=1, den2_generated=2),
                 "generated", 2)
    assert math.isclose(float(r), .5) and math.isclose(float(e), .5)
