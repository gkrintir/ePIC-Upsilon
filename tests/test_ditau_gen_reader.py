from copy import deepcopy

import awkward as ak
import pytest
import uproot

from extensions.ditau.gen_reader import CREATED_IN_SIMULATION, iter_gen_events, frame_check


def ntuple(path, *, malformed=False, nonreciprocal=False):
    v = dict(x=1.,y=2.,z=3.)
    def mc(pdg, status, sim, pb,pe, db,de):
        return dict(PDG=pdg,generatorStatus=status,simulatorStatus=sim,charge=0.,mass=.1,
                    time=.1,vertex=v,endpoint=v,momentum=v,parents_begin=pb,parents_end=pe,
                    daughters_begin=db,daughters_end=de)
    m = [mc(15,2,0,0,0,0,2), mc(22,1,CREATED_IN_SIMULATION,0,1,2,2),
         mc(16,1,0,1,1 if nonreciprocal else 2,2,2)]
    cols = {"MCParticles":ak.Array([m,m]),
            "_MCParticles_parents":ak.Array([[dict(collectionID=42,index=0),
                                               dict(collectionID=42,index=0)]]*2),
            "_MCParticles_daughters":ak.Array([[dict(collectionID=42,index=1),
                                             dict(collectionID=43 if malformed else 42,index=2)]]*2)}
    with uproot.recreate(path) as f:
        f["events"] = cols
        f["podio_metadata"] = {"events___CollectionTypeInfo":ak.Array([[dict(collectionID=42,name="MCParticles")]])}


def test_gen_only_reader_preserves_original_indices_and_units(tmp_path):
    path = tmp_path/"gen.root"
    ntuple(path)
    rows = list(iter_gen_events(path,1))
    assert rows == list(iter_gen_events(path,20))
    assert [p["source_index"] for p in rows[0]["particles"]] == [0,2]
    assert [p["parents"] for p in rows[0]["particles"]] == [[],[0]]
    assert rows[0]["particles"][0]["daughters"] == [1]
    assert rows[0]["particles"][0]["vertex"] == [1.,2.,3.]
    assert rows[0]["particles"][0]["time"] == .1
    assert rows[0]["counts"] == dict(total=3,kept=2,created_with_nonzero_status=1)
    assert rows[0]["headon_particles"] is rows[0]["header"] is None
    assert rows[0]["frame_check"]["delta"] is None


def test_broken_daughter_objectid_fails(tmp_path):
    path=tmp_path/"bad.root"; ntuple(path,malformed=True)
    with pytest.raises(ValueError,match="ObjectID"):
        list(iter_gen_events(path))


def test_parent_table_cannot_hide_a_missing_parent(tmp_path):
    path=tmp_path/"mismatch.root"; ntuple(path,nonreciprocal=True)
    with pytest.raises(ValueError,match="parent/daughter"):
        list(iter_gen_events(path))


def test_duplicate_role_is_undefined():
    def obj(pdg):
        return dict(status=2,pdg=pdg,mass=1.,px=0.,py=0.,pz=0.,parents=[])
    a = [obj(15),obj(-15)]
    b = deepcopy(a)+[obj(15)]
    chk = frame_check(a,b)
    assert chk["lab"]["mass_tautau_GeV"]==2.
    assert chk["headon"]["mass_tautau_GeV"] is None
    assert not chk["same_particle_content"]
