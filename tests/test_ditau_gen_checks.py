"""Independent, physically closed synthetic decays and failure modes."""
import math
from copy import deepcopy

import pytest

from extensions.ditau.gen_checks import C_MM_PER_NS, PDG_CTAU_MM, inspect_event


def particle(pdg, status, parents, mass, v, charge, vertex=None, time=0):
    return dict(pdg=pdg,status=status,parents=parents,mass=mass,px=v[0],py=v[1],pz=v[2],
                charge=charge,vertex=vertex or [0.,0.,0.],endpoint=vertex or [0.,0.,0.],time=time)


def pair():
    # Two back-to-back on-shell taus with beta*gamma=2 in the parent rest frame.
    # Use two massless test daughters of energy m_tau/2 in each tau rest frame.
    m=1.77; gamma=math.sqrt(5); bg=2
    g=[particle(553,2,[],2*gamma*m,(0,0,0),0)]
    for sign in (1,-1): g.append(particle(15*sign,2,[0],m,(0,0,sign*bg*m),-sign))
    for i,sign in ((1,1),(2,-1)):
        v=[0.,0.,sign*bg*PDG_CTAU_MM]; g[i]["endpoint"]=v
        t=gamma*PDG_CTAU_MM/C_MM_PER_NS
        for pdg,charge,px in ((-sign*211,-sign,m/2),(sign*16,0,-m/2)):
            g.append(particle(pdg,1,[i],0,(sign*px,0,sign*bg*m/2),charge,v,t))
    return g


def test_boosted_closure_and_flight_times():
    r=inspect_event(pair()); m=r["metrics"]
    assert (r["source"],r["status"],r["channel"])==("explicit_553","ok","hh")
    assert m["tau_stable_maxabs_GeV"] == pytest.approx([0.,0.],abs=1e-13)
    assert m["tau_direct_rest_maxabs_GeV"] == pytest.approx([0.,0.],abs=1e-13)
    assert m["pstar_opening_cos"] == pytest.approx([-1.])
    assert m["pstar_GeV"] == pytest.approx([3.54,3.54])
    assert m["pstar_residual_GeV"] == pytest.approx([0.,0.],abs=1e-13)
    assert m["proper_ctau_mm"] == pytest.approx([PDG_CTAU_MM]*2)
    assert m["time_derived_proper_ctau_mm"] == pytest.approx([PDG_CTAU_MM]*2)
    assert m["daughter_flight_mm"] == pytest.approx(m["expected_flight_mm"])
    assert m["delta_time_ns"] == pytest.approx(m["expected_delta_time_ns"])
    assert m["flight_time_residual_mm"] == pytest.approx([0.,0.],abs=1e-13)
    assert m["W_GeV"]==[]
    assert (r["legs"][0]["submode"],r["legs"][1]["stable_neutrinos"])==("h1p0pi0",{-16:1})


def test_amputated_daughter_changes_stable_closure_despite_unchanged_parent_mass():
    clean=pair(); altered=deepcopy(clean); altered[3]["px"] += 0.04
    a,b=inspect_event(clean),inspect_event(altered)
    assert a["metrics"]["mass_tautau_GeV"]==b["metrics"]["mass_tautau_GeV"]
    assert a["metrics"]["mass_stable_tautau_GeV"]!=b["metrics"]["mass_stable_tautau_GeV"]
    assert b["metrics"]["tau_stable_px_GeV"]==pytest.approx([0.04,0.])
    assert "tau_stable_nonclosure" in b["flags"]
    assert b["legs"][0]["worst_cascade"]["pdg"]==15


def test_partial_record_never_fills_a_missing_quantity_with_zero():
    g=pair(); del g[1]["endpoint"];g[3]["time"]=None;g[5]["vertex"]=[1.,0.,2.]
    r=inspect_event(g)
    assert len(r["metrics"]["flight_mm"])==1 and len(r["metrics"]["delta_time_ns"])==1
    assert {"missing_tau_vertex_or_endpoint","inconsistent_daughter_positions",
            "missing_generator_time"}<=set(r["flags"])
    g.append(deepcopy(g[1]));r=inspect_event(g)
    assert r["status"]=="ambiguous" and r["metrics"]["mass_tautau_GeV"]==[]


def test_single_cascade_has_secondary_neutrino_and_charge_failure():
    g=pair();g[3]["status"]=2
    g.extend([particle(13,1,[3],0,(0.,0.,0.),-1),particle(-14,1,[3],0,(0.,0.,0.),0)])
    g[-1]["charge"]=1
    r=inspect_event(g)
    assert {"stable_neutrinos_differ_from_primary","stable_charge_nonconservation"}<=set(r["flags"])
    assert r["legs"][0]["primary_neutrinos"]=={16:1}
    assert r["legs"][0]["stable_neutrinos"]=={-14:1,16:1}
    assert r["legs"][0]["worst_cascade"]["pdg"]==-211
    assert "tau_direct_nonclosure" not in r["flags"]


def test_pair_and_exclusive_beam_closure_checked_independently():
    g=pair()
    # Construct elastic head-on beams/recoil producing exactly this parent at rest.
    M=g[0]["mass"]; Mp=.938
    # Electron is massless and test beam proton starts at rest. Inject enough
    # energy and solve p recoil and virtual photon for exact conservation.
    # Here the electron and proton both enter at equal/opposite three-momentum;
    # the outgoing electron/proton are at rest, allowed in this diagnostic toy.
    p=(M**2+2*M*Mp)/(2*(M+Mp))
    g += [particle(11,4,[],0,(0,0,-p),-1),particle(2212,4,[],Mp,(0,0,p),1),
          particle(11,1,[7],0,(0,0,0),-1),particle(2212,1,[8],Mp,(0,0,0),1)]
    r=inspect_event(g); m=r["metrics"]
    assert m["exclusive_maxabs_GeV"]==pytest.approx([0.],abs=1e-12)
    assert m["missing_mass2_ep_GeV2"]==pytest.approx([M**2])
    assert m["W_from_recoil_GeV"]==pytest.approx(m["W_GeV"])
    assert m["Q2_GeV2"]==pytest.approx([0.])
    g[10]["px"]=.2
    r=inspect_event(g)
    assert "exclusive_vertex_nonclosure" in r["flags"] and "tau_stable_nonclosure" not in r["flags"]
