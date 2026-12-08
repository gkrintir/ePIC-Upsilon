"""Exercise the RNTuple layout and real PODIO integer offset/reference rules."""
import awkward as ak
import pytest
import uproot

from extensions.ditau.reader import FORWARD, iter_events


def event_file(path, *, taggers=True, bad_id=False, bad_bounds=False):
    def mc(pdg, status, begin, end):
        return dict(PDG=pdg, generatorStatus=status, charge=0., mass=1.,
                    momentum=dict(x=0., y=0., z=0.), parents_begin=begin, parents_end=end)

    def reco(pdg, charge, pz, energy):
        return dict(PDG=pdg, charge=charge, mass=0., energy=energy,
                    momentum=dict(x=0., y=0., z=pz))

    tag = reco(11, -1., -8., 8.)
    proton = reco(2212, 1., 90., 90.)
    mc_evt = [mc(553, 2, 0, 0), mc(11, 0, 0, 1), mc(15, 2, 1, 2),
              mc(16, 1, 2, 100 if bad_bounds else 3)]
    cols = {
        "MCParticles": [mc_evt, []],
        "_MCParticles_parents": [
            [dict(index=0, collectionID=1), dict(index=0, collectionID=1),
             dict(index=2, collectionID=99 if bad_id else 1)], []],
        "ReconstructedChargedParticles": [[tag], []],
        "ReconstructedNeutralParticlesZero": [[reco(22, 0., 2., 2.), reco(0, 0., 1., 1.)], []],
    }
    if taggers:
        cols.update({"TaggerTrackerReconstructedParticles": [[tag], []],
                     FORWARD[0]: [[proton], []], FORWARD[1]: [[dict(proton, PDG=211)], []]})
    with uproot.recreate(path) as f:
        f["events"] = {k: ak.Array(v) for k, v in cols.items()}
        f["podio_metadata"] = {
            "events___CollectionTypeInfo": ak.Array([[
                dict(name="MCParticles", collectionID=1),
                dict(name="EcalBarrelClusters", collectionID=2),
                dict(name="HcalBarrelClusters", collectionID=3),
            ]])
        }


def test_real_layout_and_chunk_boundaries(tmp_path):
    path = tmp_path / "events.root"
    event_file(path)
    rows = list(iter_events(path, 1, proton_beam_energy=130))
    assert rows == list(iter_events(path, 1000, proton_beam_energy=130))
    e, empty = rows
    assert [p["source_index"] for p in e["particles"]] == [0, 2, 3]
    assert [p["parents"] for p in e["particles"]] == [[], [0], [1]]
    assert [p["pdg"] for p in e["neutral"]] == [22, 0]  # stored unknown stays unknown
    assert e["charged"][0]["is_tagger_electron"]
    assert e["tagger_electrons"][0]["pz"] == -8
    assert e["proton_tag"] and [p["pdg"] for p in e["recoil_protons"]] == [2212]
    assert empty["entry"] == 1 and empty["particles"] == [] and empty["charged"] == []
    assert empty["proton_tag"] is False


def test_missing_optional_readouts_are_unknown(tmp_path):
    path = tmp_path / "events.root"
    event_file(path, taggers=False)
    e = next(iter_events(path, proton_beam_energy=130))
    assert e["tagger_electrons"] is None and e["proton_tag"] is None and e["recoil_protons"] is None
    assert not e["charged"][0]["is_tagger_electron"]


@pytest.mark.parametrize("kwargs", [{"bad_bounds": True}, {"bad_id": True}])
def test_corrupt_mc_relations_are_fatal(tmp_path, kwargs):
    path = tmp_path / "events.root"
    event_file(path, **kwargs)
    with pytest.raises(ValueError, match="parent"):
        list(iter_events(path))


def test_reject_invalid_options():
    with pytest.raises(ValueError, match="step_size"):
        list(iter_events("nonexistent", 0))
    with pytest.raises(ValueError, match="proton_beam_energy"):
        list(iter_events("nonexistent", proton_beam_energy=float("nan")))
