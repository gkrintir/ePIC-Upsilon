"""Independent checks of event-paired flavour errors and the decay-in-flight boost."""
import json
import math
import numpy as np
import pytest

from extensions.ditau.gen_decays import DecayCheck, MODES, _chi2_tail, _energy_angle


def event(a, b):
    return {"status":"ok", "channel":"".join(sorted((a,b),key=MODES.index)),
            "tau_minus":{"mode":a}, "tau_plus":{"mode":b}}


def test_pair_errors_and_sparse_tests():
    # Treating these 4 legs as independent would underestimate the uncertainty.
    d=DecayCheck()
    d.add(event("e","e"))
    d.add(event("h","h"))
    d.add({"status":"ambiguous","reason":"two_vertices"})
    r=d.result()
    assert (r["generated"],r["classified"],r["unresolved"]) == (3,2,{"two_vertices":1})
    assert r["modes"]["e"]["fraction"] == .5
    assert r["modes"]["e"]["se"] == .5
    assert r["modes"]["e"]["charge_difference_se"] == 0
    assert r["channels"]["ee"]["n"] == r["channels"]["hh"]["n"] == 1
    assert r["status"] == "conditional_on_classified"
    assert all(t["p_value"] is None for t in r["tests"].values())
    assert r["rest_frame"]["e"]["x"]["status"] == "unavailable"
    assert r["leptonic_angle_pair"]["pearson_r"] is None
    json.dumps(r, allow_nan=False)


def test_symmetric_factorized_table_and_merge():
    ds=[DecayCheck(),DecayCheck()]
    vals=(3,5,9)
    for i,a in enumerate(MODES):
        for j,b in enumerate(MODES):
            for k in range(vals[i]*vals[j]):
                ds[k%2].add(event(a,b))
    both=ds[0].merge(ds[1]).result()
    assert both["signed_counts"] == np.outer(vals,vals).tolist()
    assert both["channels"]["eh"]["n"] == 54
    assert both["tests"]["signed_mode_independence"]["p_value"] == 1
    assert both["tests"]["charge_exchange_symmetry"]["p_value"] == 1
    assert both["tests"]["pdg_six_channels"]["p_value"] < 1
    assert sum(c["reference"] for c in both["channels"].values()) == pytest.approx(1)
    assert both["modes"]["h"]["reference_se"] is None
    # Known χ²_1, χ²_2 and χ²_5 95th percentiles.
    for x,k in ((3.84146,1),(5.99146,2),(11.0705,5)):
        assert _chi2_tail(x,k) == pytest.approx(.05,abs=.000002)


def test_conditional_pearson_finds_mode_association_without_charge_asymmetry():
    d=DecayCheck()
    for i,a in enumerate(MODES):
        for j,b in enumerate(MODES):
            for _ in range(11 + 70*(i==j)):
                d.add(event(a,b))
    t=d.result()["tests"]
    assert t["signed_mode_independence"]["p_value"]<1e-10
    assert t["charge_exchange_symmetry"]["p_value"]==1


def _boost_z(p,v):
    gamma=1/math.sqrt(1-v*v)
    x,y,z,e=p
    return (x,y,gamma*(z+v*e),gamma*(e+v*z))


def test_boost_and_helicity_angle_convention():
    # Tau mass 2, E*=0.6, cosθ*=0.8. Opposite tau moves along -z in this frame.
    tau=(0,0,0,2)
    lepton=(.36,0,.48,.60)
    pair=(0,0,-3,7)
    assert _energy_angle(lepton,tau,pair)==pytest.approx((.6,.8))
    assert _energy_angle(*[_boost_z(v,.75) for v in (lepton,tau,pair)])==pytest.approx((.6,.8))
    assert _energy_angle(lepton,tau,(0,0,0,4))[1] is None


def test_prompt_radiative_lepton_is_not_a_conversion_or_photon_sum():
    parts=[dict(pdg=15,px=0.,py=0.,pz=0.,mass=2.,parents=[]),
           dict(pdg=11,px=.6,py=0.,pz=0.,mass=0.,parents=[0]),
           dict(pdg=22,px=.2,py=0.,pz=0.,mass=0.,parents=[0]),
           dict(pdg=11,px=.1,py=0.,pz=0.,mass=0.,parents=[2])]
    t=event("e","h")
    t["tau_minus"].update(visible_indices=[1,3], visible_pdg_counts={"11":2},neutrino_pdg_counts={"-12":1,"16":1},
                          visible_p4=[.7,0,0,.7],invisible_p4=[-.7,0,0,1.3])
    t["tau_plus"].update(visible_p4=[0,0,-1,2],invisible_p4=[0,0,-2,3])
    d=DecayCheck()
    d.add(t,parts)
    r=d.result()
    assert r["rest_frame"]["e"]["x"]["available"]==1
    assert r["rest_frame_three_body"]["e"]["x"]["available"]==0
    h=r["rest_frame"]["e"]["x"]
    assert h["counts"][h["edges"].index(.6)]==1
    assert sum(h["reference"])==pytest.approx(1)
    assert r["rest_frame"]["e"]["costheta"]["reference"] is None
    # Without the ancestry the visible energy cannot be silently called the prompt lepton energy.
    fallback=DecayCheck();fallback.add(t)
    assert fallback.result()["rest_frame"]["e"]["x"]["available"]==0


def test_empty_sample_and_inconsistent_channels():
    out=DecayCheck().result()
    assert out["generated"]==0 and out["status"]=="no_classified_events"
    json.dumps(out,allow_nan=False)
    with pytest.raises(ValueError, match="inconsistent"):
        DecayCheck().add({**event("e","mu"),"channel":"ee"})
