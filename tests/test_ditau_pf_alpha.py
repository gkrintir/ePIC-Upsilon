import pytest

from extensions.ditau.pf_alpha import _event, _massless


def event(*, repeated=False, shared_hits=False):
    c = "EcalBarrelRemnantClusters"
    h = "HcalBarrelRemnantClusters"
    link = lambda cid, i: {"collectionID": cid, "index": i}
    def cand(a, b):
        return {"energy": 0, "momentum": dict(x=0,y=0,z=0), "PDG":0,
                "clusters_begin":a, "clusters_end":b}
    def rem(e, x):
        return {"position": dict(x=x,y=0,z=0), "energy": e, "hits_begin":0, "hits_end":1}
    return dict(neutral={"Barrel":[cand(0,2 + repeated)]}, charged={"Barrel":[cand(0,0)]},
                remnant_links={"Barrel":[link(1,0),link(2,0)] + ([link(2,0)] if repeated else [])},
                remnants={c:[rem(1,1)], h:[rem(3,-1)]},
                hit_links={c:[link(10,0)], h:[link(10 if shared_hits else 20,0)]}, names={1:c,2:h,10:"EcalHits",20:"HcalHits"},
                efzero=[dict(momentum=dict(x=2,y=0,z=0), energy=2, charge=0)],entry=0)


def test_candidate_p4_from_constituents_once_for_mixed_ecal_hcal():
    a = _event(**event(shared_hits=True))
    assert a["status"] == "ok"
    assert a["alpha_neutral_p4"] == (-2.,0.,0.,4.)
    assert a["efzero_neutral_p4"] == (2.,0.,0.,2.)
    assert a["alpha_ecal_neutral_p4"] == (1.,0.,0.,1.)
    assert a["counts"]["n_mixed_candidates"] == 1
    assert a["counts"]["events_with_shared_hits"] == 1
    assert a["counts"]["n_shared_hit_references"] == 1
    assert a["counts"]["n_native_charged_nonzero_p4"] == 0


def test_duplicate_or_unreferenced_clusters_never_become_valid_energy():
    a = _event(**event(repeated=True))
    assert a["status"] == "duplicate_remnant_link"
    assert a["alpha_neutral_p4"] is None
    b = event()
    b["neutral"]["Barrel"][0]["clusters_end"] = 1
    b["remnant_links"]["Barrel"].pop()
    a = _event(**b)
    assert a["status"] == "unreferenced_remnant"
    assert a["alpha_ecal_neutral_p4"] is None


def test_foreign_dangling_or_gapped_relation_is_rejected():
    for key, value in [("index", 1), ("index", -1), ("collectionID", 99)]:
        b = event(); b["remnant_links"]["Barrel"][0][key] = value
        with pytest.raises(ValueError):
            _event(**b)
    b = event(); b["hit_links"]["EcalBarrelRemnantClusters"][0]["index"] = -1
    with pytest.raises(ValueError):
        _event(**b)
    b = event(); b["neutral"]["Barrel"][0]["clusters_begin"] = 1
    with pytest.raises(ValueError):
        _event(**b)


def test_massless_spatial_normalization_and_invalid_energy():
    assert _massless(dict(energy=5, position=dict(x=0,y=3,z=4))) == pytest.approx((0,3,4,5))
    for x,e in ((0,1),(1,float("nan")),(1,-1)):
        assert _massless(dict(energy=e, position=dict(x=x,y=0,z=0))) is None
    assert _massless(dict(energy=0, position=dict(x=0,y=0,z=0))) == (0,0,0,0)
