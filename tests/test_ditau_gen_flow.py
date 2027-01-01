"""The event-wide closure catches unassigned activity beyond both tau trees."""
import pytest

from extensions.ditau.gen_flow import flow


def record(final_extra=None):
    def p(pdg, status, energy, parents=(), mass=0):
        return dict(pdg=pdg,status=status,px=energy,py=0.,pz=0.,mass=mass,parents=parents)
    # Collinear artificial event for exact 4-vector bookkeeping. The beams are
    # dimensionless test vectors; this fixture is intentionally not an ep model.
    g=[p(11,4,8),p(2212,4,20),p(11,1,3,(0,)),p(22,13,5,(0,)),p(2212,1,15,(1,3)),
       p(15,2,6,(1,3)),p(-15,2,4,(1,3)),
       p(211,1,3,(5,)),p(16,1,3,(5,)),p(-211,1,3,(6,)),p(-16,1,1,(6,))]
    if final_extra: g.append(final_extra)
    return g


def test_closed_event_and_extra_visible_particle_outside_taus():
    g=record(); out=flow(g)
    assert not out["flags"] and max(abs(v) for v in out["metrics"].values()) == 0
    extra=dict(pdg=22,status=1,px=1.,py=0.,pz=0.,mass=0.,parents=[1])
    result=flow(record(extra))
    assert "unexpected_non_tau_final_state" in result["flags"]
    assert result["metrics"]["missing_minus_nu_E"] == -1.
    assert result["metrics"]["hadron_vertex_maxabs"] == 0.


def test_spacelike_photon_and_neutrino_ancestry_or_missing_beams():
    g=record();g[3]["mass"]=-.5
    result=flow(g)
    assert result["metrics"]["Q2_record_minus_electron"] == pytest.approx(.25)
    assert result["metrics"]["electron_vertex_E"] < 0
    assert result["metrics"]["hadron_vertex_E"] > 0
    g[8]["parents"]=[1]
    assert "neutrino_outside_unique_tau_tree" in flow(g)["flags"]
    g[0]["status"]=2
    result=flow(g)
    assert not result["metrics"] and result["flags"] == ["nonunique_or_additional_incident_particles"]


def test_published_flow_has_only_aggregate_statistics():
    from pathlib import Path
    import json
    p=Path(__file__).resolve().parents[1]/"extensions"/"ditau"/"pilot"/"gen_flow.json"
    text=p.read_text()
    out=json.loads(text)
    assert set(out)=={"units","component_tolerance_GeV","Q2_boundary_GeV2","samples"}
    assert set(out["samples"])=={"exclusive-Upsilon1S-Ditau","exclusive-Upsilon1S-hiacc-Ditau",
                                  "exclusive-Upsilon1S-hidiv-Ditau"}
    for d in out["samples"].values():
        assert set(d)=={"files","events","flags","metrics","above_tolerance_count"}
        assert type(d["files"]) is int and type(d["events"]) is int
        assert type(d["above_tolerance_count"]) is int
        assert all(type(v) is int for v in d["flags"].values())
        for stats in d["metrics"].values():
            assert set(stats)=={"n","max_abs","median","q95_abs"}
            assert all(type(v) in (int,float) for v in stats.values())
    assert not any(token in text for token in ("://", ".root", "sha256", '"entry"', '"url"', '"worst_Q2"'))


def test_default_report_does_not_forward_private_receipt(tmp_path, monkeypatch):
    import gzip
    import json
    from collections import Counter
    from extensions.ditau import gen_flow
    sample="exclusive-Upsilon1S-Ditau"
    private={"files":[{"url":"private-location-marker","size":8,"events":2,"sha256":"local-digest-marker"}]}
    receipt=tmp_path/"local.json.gz"
    with gzip.open(receipt,"wt") as f: json.dump({"samples":{sample:private}},f)
    class Local:
        def __init__(self, **kwargs): pass
        def __enter__(self): return self
        def __exit__(self,*args): pass
        def map(self,fn,jobs): return map(fn,jobs)
    monkeypatch.setattr(gen_flow,"ProcessPoolExecutor",Local)
    monkeypatch.setattr(gen_flow,"inspect_file",
        lambda task: (task[0],2,Counter(),{"missing_minus_nu_maxabs":[.0003,.002]},1))
    out=gen_flow.run(receipt,tmp_path,1)
    encoded=json.dumps(out)
    assert "private-location-marker" not in encoded and "local-digest-marker" not in encoded
    d=out["samples"][sample]
    assert set(d)=={"events","files","flags","metrics","above_tolerance_count"}
    assert d["above_tolerance_count"]==1 and d["metrics"]["missing_minus_nu_maxabs"]["max_abs"]==.002
