"""Integration of pinned selection, file reader, event ledger and sharded reports."""
import math

import pytest

from extensions.ditau import calo, merge, run, samples
from extensions.ditau.observables import invisible_balance, matched_pair, tagged_kinematics
from extensions.ditau.report import build_report

SAMPLE = "exclusive-Upsilon1S-Ditau"


def test_low_deposit_boundaries():
    track = dict(pdg=-211, charge=-1, px=2., py=0., pz=0., ecal=None, hcal=0.2)
    assert calo.low_deposit(track)["pdg"] == 13
    assert track["pdg"] == -211
    for change in ({"pdg":11}, {"hcal":None}, {"hcal":0.0}, {"ecal":0.50}, {"hcal":0.70},
                   {"charge":0}, {"px":0.7}):
        p = {**track, **change}
        assert calo.low_deposit(p) == p


def test_kinematics_leg_pair_and_neutrinos():
    t = {"status":"ok","tau_minus":{"visible_p4":[-2,0,0,2]},
         "tau_plus":{"visible_p4":[3,0,0,3]}, "invisible_p4":[0,3,0,5]}
    legs = [dict(charge=q, eta=0, phi=phi, px=x, py=0, pz=0, energy=abs(x))
            for q,phi,x in [(-1,math.pi,-2),(1,0,3)]]
    cand = dict(channel="ee",legs=legs)
    assert matched_pair(t, cand)
    assert not matched_pair(t, {**cand, "legs":[{**p,"charge":-p["charge"]} for p in legs]})
    empty = tagged_kinematics(None, [], 9, 130)
    assert empty["missing_mass2"] is None and empty["n_electron_tags"] is None
    full = {**empty, "recoil_p4":(1,3,0,10)}
    pf = {"status":"double_tag","missing_pt":3.2,"missing_mass2":15.9}
    inv = invisible_balance(t,cand,full,pf)
    assert inv["truth_pt"] == inv["tagged_missing_pt"] == 3
    assert inv["truth_mass2"] == inv["tagged_missing_mass2"] == 16
    assert invisible_balance(t,cand,empty,pf)["tagged_missing_pt"] is None
    assert invisible_balance(t,cand,full,dict(pf,status="possible_tag_overlap"))["tagged_missing_pt"] is None


def test_run_merge_report_and_corruption(tmp_path, monkeypatch):
    # Mock only the disk reader. No generated or selected row may silently disappear.
    def fake_reader(*args, **kw):
        for i in range(2):
            yield dict(entry=i, particles=[], charged=[], neutral=[], tagger_electrons=[],
                       recoil_protons=[], proton_tag=False)
    monkeypatch.setattr(run.reader,"iter_events",fake_reader)
    s1,s2 = (samples.select(SAMPLE, offset=i, limit=1) for i in (0,1))
    a,b = tmp_path/"shard0",tmp_path/"shard1"
    assert run.analyze(s1,a)["n_events"] == 2
    assert run.analyze(s2,b)["n_events"] == 2
    merged = tmp_path/"full"
    assert merge.merge([a,b],merged)["n_events"] == 4
    report = build_report(merged)
    assert report["counts"]["inclusive"]["unresolved"]["missed"] == 4
    with pytest.raises((ValueError,FileExistsError)):
        run.analyze(s1,a)
    with pytest.raises(ValueError,match="duplicate"):
        merge.merge([a,a],tmp_path/"double")
    (b/"events.jsonl").write_bytes((b/"events.jsonl").read_bytes()+b"\n")
    with pytest.raises(ValueError,match="checksum"):
        merge.merge([a,b],tmp_path/"bad")
    assert not (tmp_path/"bad").exists()
    bad_selection = {**s1, "files":s2["files"]*2}
    with pytest.raises(ValueError,match="duplicate"):
        run.validate_selection(bad_selection)
    s1["sample"] = "exclusive-Upsilon1S-hiacc-Ditau"
    with pytest.raises(ValueError):
        run.validate_selection(s1)
