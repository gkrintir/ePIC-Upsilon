"""Independent generator four-vector, book-keeping and space-time checks.

No reconstruction or baseline decay-classification functions are called. Four-vectors
are (px,py,pz,E), in GeV. Closure residuals are sum(daughters) minus parent, or
sum(outgoing) minus sum(incoming). Stored generator masses are used throughout.
The public API is inspect_event(particles); results retain flags for incomplete
records and empty metric arrays for undefined quantities.
"""
import math
from collections import Counter

# PDG 2025 values; see https://pdg.lbl.gov/2025/listings/rpp2025-list-upsilon-1S.pdf
# and https://pdg.lbl.gov/2025/download/db2024.pdf#page=20 .
PDG_UPSILON_GEV = 9.46040
PDG_TAU_GEV = 1.77693
PDG_CTAU_MM = 0.08703
C_MM_PER_NS = 299.792458
LIMITS = dict(decay_component_GeV=1e-4, exclusive_component_GeV=1e-3,
              mass_reference_difference_GeV=0.010, charge_e=1e-5,
              vertex_mm=1e-8, time_ns=1e-12)
_AXES = ("px", "py", "pz", "E")
_CLOSURES = ("tau_direct", "tau_stable", "tau_direct_rest", "tau_stable_rest",
             "exclusive", "exclusive_stable", "pair_stable")
METRICS = (
    "mass_tautau_GeV", "mass_stable_tautau_GeV", "mass_reference_residual_GeV",
    "visible_mass_GeV", "invisible_mass_GeV", "tau_mass_GeV", "tau_mass_from_stable_GeV",
    "pstar_GeV", "pstar_residual_GeV", "pstar_reference_residual_GeV",
    "pstar_opening_cos", "W_GeV", "W_from_recoil_GeV", "W_recoil_residual_GeV",
    "Q2_GeV2", "stored_gamma_Q2_GeV2", "abs_t_GeV2", "y", "stored_upsilon_mass_GeV",
    "flight_mm", "daughter_flight_mm", "daughter_endpoint_separation_mm",
    "expected_flight_mm", "proper_ctau_mm", "delta_time_ns", "expected_delta_time_ns",
    "time_derived_proper_ctau_mm", "flight_time_residual_mm", "direct_charge_residual_e",
    "stable_charge_residual_e", "stable_neutrino_count", "missing_mass2_ep_GeV2",
    "worst_cascade_maxabs_GeV",
    *(f"{tag}_{k}_GeV" for tag in _CLOSURES for k in (*_AXES, "maxabs")),
)


class _Record(Exception):
    pass


def _p4(p):
    x, y, z, m = (p[k] for k in ("px", "py", "pz", "mass"))
    if not all(math.isfinite(v) for v in (x, y, z, m)):
        raise _Record("nonfinite_particle_kinematics")
    if m < 0 and p["pdg"] != 22:
        raise _Record("negative_mass_for_timelike_particle")
    e2 = math.fsum((x*x, y*y, z*z, m*abs(m)))
    if e2 < 0:
        raise _Record("unphysical_signed_mass")
    return (x, y, z, math.sqrt(e2))


def _sum(ps):
    return tuple(math.fsum(v) for v in zip(*ps, strict=True))


def _sub(a, b):
    return tuple(x-y for x, y in zip(a, b, strict=True))


def _dot(a, b):
    return math.fsum([a[3]*b[3], *(-a[i]*b[i] for i in range(3))])


def _mass(a):
    m2 = _dot(a, a)
    if m2 < -1e-8:
        raise _Record("spacelike_final_state")
    return math.sqrt(max(0., m2))


def _boost_to_rest(v, ref):
    mass = _mass(ref)
    if mass <= 0 or ref[3] < mass - 1e-12:
        raise _Record("no_parent_rest_frame")
    # E' = P·v / m, p' = p + P [(Pspatial·p)/(m(E_P+m)) - E_v/m].
    factor = (math.fsum(ref[i]*v[i] for i in range(3))/(ref[3]+mass) - v[3])/mass
    return tuple(v[i] + factor*ref[i] for i in range(3)) + (_dot(ref, v)/mass,)


def _pstar(m, a, b):
    return math.sqrt(max(0., (m-a-b)*(m+a+b)*(m-a+b)*(m+a-b)))/(2*m) if m>0 else None


def _xyz(value):
    if isinstance(value, dict):
        value = [value.get(k) for k in "xyz"]
    if not isinstance(value, (list, tuple)) or len(value)!=3:
        return None
    return tuple(value) if all(isinstance(x,(int,float)) and math.isfinite(x) for x in value) else None


def inspect_event(particles):
    """Return sparse metric lists, two diagnostic legs, indices and audit flags.

    status is 'ok' when one identifiable tau pair and both terminal decay
    systems are present, including rows with diagnostic flags. An ambiguous
    or incomplete row is retained; fields completed before a failure survive.
    """
    g = particles
    out = dict(status="unclassified", source=None, channel=None, flags=[],
               metrics={k: [] for k in METRICS}, legs=[], references={})
    m = out["metrics"]
    flags = set()

    def val(key, v):
        if v is not None and math.isfinite(v):
            m[key].append(v)

    def closure(tag, v):
        high = max(map(abs, v))
        for k, x in zip(_AXES, v, strict=True):
            val(f"{tag}_{k}_GeV", x)
        val(tag+"_maxabs_GeV", high)
        return high

    try:
        ix = [i for i,p in enumerate(g) if p["status"]>0]
        children = {i:set() for i in ix}
        parents = {i:set(g[i]["parents"]) for i in ix}
        for i, pp in parents.items():
            if any(j not in children for j in pp):
                raise _Record("broken_parent_relation")
            for j in pp:
                children[j].add(i)
        minus = [i for i in ix if g[i]["pdg"]==15 and all(g[j]["pdg"]!=15 for j in parents[i])]
        plus = [i for i in ix if g[i]["pdg"]==-15 and all(g[j]["pdg"]!=-15 for j in parents[i])]
        if len(minus)>1 or len(plus)>1:
            raise _Record("ambiguous_tau_pair")
        if not minus or not plus:
            raise _Record("missing_tau_pair")
        a, b = minus[0], plus[0]
        common = parents[a]&parents[b]
        explicit = [i for i in common if g[i]["pdg"]==553]
        gammas = [i for i in common if g[i]["pdg"]==22 and g[i]["status"]==13]
        beam_ps = [i for i in common if g[i]["pdg"]==2212 and g[i]["status"]==4]
        if len(explicit)==1:
            out["source"]="explicit_553"
            val("stored_upsilon_mass_GeV",g[explicit[0]]["mass"])
        elif (parents[a]==parents[b] and len(common)==2 and len(gammas)==len(beam_ps)==1
              and any(g[j]["pdg"]==11 and g[j]["status"]==4 for j in parents[gammas[0]])
              and sorted((g[j]["pdg"],g[j]["status"]) for j in children[gammas[0]]&children[beam_ps[0]])
              == [(-15,2),(15,2),(2212,1)]):
            out["source"]="slight_gamma_p_vertex"
        else:
            raise _Record("unidentified_production_vertex")
        out["references"].update(tau_minus_index=a, tau_plus_index=b)
        vectors = {}
        def p4(i):
            if i not in vectors:
                vectors[i]=_p4(g[i])
            return vectors[i]
        def sum_ids(indices):
            return _sum([p4(i) for i in indices]) if indices else (0.,0.,0.,0.)
        pair = sum_ids([a,b])
        mass = _mass(pair)
        val("mass_tautau_GeV",mass)
        val("mass_reference_residual_GeV",mass-PDG_UPSILON_GEV)
        if abs(mass-PDG_UPSILON_GEV)>LIMITS["mass_reference_difference_GeV"]:
            flags.add("parent_mass_far_from_upsilon")
        star = [_boost_to_rest(p4(i),pair)[:3] for i in (a,b)]
        pnorm = [math.hypot(*s) for s in star]
        expected = _pstar(mass,g[a]["mass"],g[b]["mass"])
        reference = _pstar(PDG_UPSILON_GEV,PDG_TAU_GEV,PDG_TAU_GEV)
        for p in pnorm:
            val("pstar_GeV",p)
            val("pstar_residual_GeV",p-expected)
            val("pstar_reference_residual_GeV",p-reference)
        if min(pnorm)>0:
            val("pstar_opening_cos",math.fsum(x*y for x,y in zip(*star))/(pnorm[0]*pnorm[1]))
        if len(gammas)==1:
            val("stored_gamma_Q2_GeV2",-g[gammas[0]]["mass"]*abs(g[gammas[0]]["mass"]))
        # Derive beam kinematics from both DIS and exclusive recoil. The latter
        # would reveal altered tau lab boosts even if their invariant mass stays right.
        def unique(pdg,status,parent=None):
            found=[i for i in ix if g[i]["pdg"]==pdg and g[i]["status"]==status
                   and (parent is None or parent in parents[i])]
            return found[0] if len(found)==1 else None
        k, P = unique(11,4), unique(2212,4)
        kp = unique(11,1,k) if k is not None else None
        pp = unique(2212,1,P) if P is not None else None
        out["references"].update(e_beam=k,p_beam=P,scattered_e=kp,recoil_p=pp)
        recoil = None
        if None in (k,P,kp,pp):
            flags.add("incomplete_or_ambiguous_ep_kinematics")
        if P is not None and pp is not None:
            transfer = _sub(p4(P),p4(pp))
            val("abs_t_GeV2",-_dot(transfer,transfer))
        if pp is not None:
            val("W_from_recoil_GeV",_mass(_sum([p4(pp),pair])))
        if None not in (k,P,kp):
            q = _sub(p4(k),p4(kp))
            val("Q2_GeV2",-_dot(q,q))
            denom = _dot(p4(P),p4(k))
            if denom>0:
                val("y",_dot(p4(P),q)/denom)
            had = _sum([p4(P),q])
            val("W_GeV",_mass(had))
            if pp is not None:
                recoil = _sub(had,p4(pp))
                val("missing_mass2_ep_GeV2",_dot(recoil,recoil))
                val("W_recoil_residual_GeV",m["W_from_recoil_GeV"][0]-m["W_GeV"][0])
                if closure("exclusive",_sub(pair,recoil)) > LIMITS["exclusive_component_GeV"]:
                    flags.add("exclusive_vertex_nonclosure")

        def descendants(root):
            # Topological walk through generator particles, stopping at stable particles.
            seen, active, stable = set(), set(), set()
            def walk(i):
                if i in active:
                    raise _Record("cyclic_decay_graph")
                if i in seen:
                    return
                seen.add(i)
                if g[i]["status"]==1:
                    stable.add(i)
                    return
                if not children[i]:
                    raise _Record("missing_decay_products")
                active.add(i)
                for j in children[i]:
                    walk(j)
                active.remove(i)
            walk(root)
            return seen,stable

        systems=[]; visibles=[]; invisibles=[]; claimed=set()
        for root,sign in ((a,1),(b,-1)):
            seen, st = descendants(root)
            if claimed & seen:
                raise _Record("shared_tau_descendants")
            claimed.update(seen)
            # A linear same-PDG copy chain may carry radiation. The root-to-all
            # closure and last-copy direct weak closure then have different, valid parents.
            i=root
            while True:
                copies=[j for j in children[i] if g[j]["pdg"]==sign*15]
                if len(copies)>1: raise _Record("ambiguous_tau_copies")
                if not copies: break
                i=copies[0]
            direct=children[i]
            weak=set()
            def unwrap(j):
                if abs(g[j]["pdg"])==24 and children[j]:
                    for u in children[j]: unwrap(u)
                else: weak.add(j)
            for j in direct: unwrap(j)
            linear = [sign*g[j]["pdg"] for j in weak]
            flavors=[name for name,pdg in (("e",11),("mu",13)) if pdg in linear and -(pdg+1) in linear]
            had = any(100<=abs(x)<1_000_000_000 for x in linear)
            mode = flavors[0] if len(flavors)==1 and not had else "h" if had and not flavors else None
            inv={j for j in st if abs(g[j]["pdg"]) in (12,14,16,18)}
            vis=st-inv
            if not vis: flags.add("no_visible_products")
            sd = sum_ids(st)
            systems.append(sd); visibles.append(sum_ids(vis)); invisibles.append(sum_ids(inv))
            nu_primary = Counter(g[j]["pdg"] for j in weak if abs(g[j]["pdg"]) in (12,14,16,18))
            nu_stable = Counter(g[j]["pdg"] for j in inv)
            expected_nu = {sign*16:1}
            if mode in ("e","mu"):
                expected_nu[sign*(-12 if mode=="e" else -14)]=1
            if mode is None: flags.add("unidentified_tau_mode")
            if nu_primary!=expected_nu: flags.add("unexpected_primary_neutrinos")
            if nu_primary!=nu_stable: flags.add("stable_neutrinos_differ_from_primary")
            v1=_sub(sum_ids(direct),p4(i))
            v2=_sub(sd,p4(root))
            leg = dict(charge=-sign,root_index=root,weak_index=i,mode=mode,
                       primary_neutrinos=dict(sorted(nu_primary.items())),
                       stable_neutrinos=dict(sorted(nu_stable.items())),
                       visible_pdgs=dict(sorted(Counter(g[j]["pdg"] for j in vis).items())),
                       direct_maxabs_GeV=closure("tau_direct",v1),
                       stable_maxabs_GeV=closure("tau_stable",v2),
                       worst_cascade=None)
            leg["prongs"] = (sum(abs(g[j]["charge"])>0.5 for j in vis)
                              if all(isinstance(g[j].get("charge"), (int,float))
                                     and math.isfinite(g[j]["charge"]) for j in vis) else None)
            leg["n_pi0"] = sum(abs(g[j]["pdg"])==111 and
                                not any(abs(g[u]["pdg"])==111 for u in children[j]) for j in seen)
            leg["submode"] = (f"h{leg['prongs'] if leg['prongs'] is not None else 'X'}p{leg['n_pi0']}pi0"
                              if mode=="h" else mode)
            out["legs"].append(leg)
            closure("tau_direct_rest",_boost_to_rest(v1,p4(i)))
            closure("tau_stable_rest",_boost_to_rest(v2,p4(root)))
            if leg["direct_maxabs_GeV"]>LIMITS["decay_component_GeV"]: flags.add("tau_direct_nonclosure")
            if leg["stable_maxabs_GeV"]>LIMITS["decay_component_GeV"]: flags.add("tau_stable_nonclosure")
            worst=None
            for j in sorted(seen - st):
                if children[j]:
                    sub=_sub(sum_ids(children[j]),p4(j))
                    high=max(map(abs,sub))
                    if worst is None or high>worst["maxabs_GeV"]:
                        worst=dict(parent_index=j,pdg=g[j]["pdg"],daughter_pdgs=sorted(g[t]["pdg"] for t in children[j]),
                                   residual_GeV=list(sub),maxabs_GeV=high)
            leg["worst_cascade"]=worst
            if worst: val("worst_cascade_maxabs_GeV",worst["maxabs_GeV"])
            for key,subset,parent in (("direct",direct,i),("stable",st,root)):
                if any(g[j].get("charge") is None or not math.isfinite(g[j]["charge"]) for j in {*subset,parent}):
                    flags.add("missing_generator_charge"); continue
                diff=math.fsum(g[j]["charge"] for j in subset)-g[parent]["charge"]
                val(key+"_charge_residual_e",diff)
                if abs(diff)>LIMITS["charge_e"] or abs(g[parent]["charge"]+sign)>LIMITS["charge_e"]:
                    flags.add(key+"_charge_nonconservation")
            val("stable_neutrino_count",len(inv))
            val("tau_mass_GeV",g[root]["mass"])
            val("tau_mass_from_stable_GeV",_mass(sd))
            _lifetime(g,root,i,direct,p4,leg,val,flags)
        if all(s["mode"] is not None for s in out["legs"]):
            out["channel"]="".join(sorted((l["mode"] for l in out["legs"]),key=("e","mu","h").index))
        stable_pair=_sum(systems)
        val("mass_stable_tautau_GeV",_mass(stable_pair))
        val("visible_mass_GeV",_mass(_sum(visibles)))
        val("invisible_mass_GeV",_mass(_sum(invisibles)))
        closure("pair_stable",_sub(stable_pair,pair))
        if recoil is not None:
            if closure("exclusive_stable",_sub(stable_pair,recoil)) > LIMITS["exclusive_component_GeV"]:
                flags.add("exclusive_stable_nonclosure")
        out["status"]="ok" if out["channel"] is not None else "unclassified"
    except _Record as err:
        flags.add(str(err))
        out["status"]="ambiguous" if any(s in str(err) for s in ("ambiguous","cyclic","shared")) else "unclassified"
    out["flags"]=sorted(flags)
    return out


def _lifetime(parts, root, last, daughters, p4, leg, val, flags):
    """Endpoint and direct-daughter measurements are independent record checks.

    There is no EDM endpoint-time field. Use the common daughter creation time;
    disagreement makes the measured interval unavailable. Lifetime expectation
    is an ensemble mean for a particle of this momentum, not an eventwise target.
    """
    p=parts[root]; mom=math.hypot(*p4(root)[:3]); mass=p["mass"]
    if mass<=0:
        flags.add("unphysical_tau_mass");return
    expected=PDG_CTAU_MM*mom/mass
    gamma=p4(root)[3]/mass
    val("expected_flight_mm",expected)
    val("expected_delta_time_ns",PDG_CTAU_MM*gamma/C_MM_PER_NS)
    origin=_xyz(p.get("vertex")); endpoint=_xyz(parts[last].get("endpoint"))
    leg["flight_mm"]=None;leg["expected_flight_mm"]=expected
    if origin is not None and endpoint is not None:
        length=math.dist(origin,endpoint);leg["flight_mm"]=length
        val("flight_mm",length)
        if mom>0: val("proper_ctau_mm",length*mass/mom)
        if length<=LIMITS["vertex_mm"]: flags.add("coincident_tau_endpoint")
    else:
        flags.add("missing_tau_vertex_or_endpoint")
    positions=[_xyz(parts[j].get("vertex")) for j in sorted(daughters)]
    if origin is not None and positions and all(v is not None for v in positions):
        if any(math.dist(positions[0],v)>LIMITS["vertex_mm"] for v in positions):
            flags.add("inconsistent_daughter_positions")
        else:
            val("daughter_flight_mm",math.dist(origin,positions[0]))
            if endpoint is not None:
                sep=math.dist(endpoint,positions[0]); val("daughter_endpoint_separation_mm",sep)
                if sep>LIMITS["vertex_mm"]: flags.add("endpoint_daughter_mismatch")
    else: flags.add("missing_daughter_positions")
    t0=p.get("time"); times=[parts[j].get("time") for j in daughters]
    if t0 is None or not math.isfinite(t0) or not times or any(t is None or not math.isfinite(t) for t in times):
        flags.add("missing_generator_time");return
    if max(times)-min(times)>LIMITS["time_ns"]:
        flags.add("inconsistent_daughter_times");return
    dt=math.fsum(times)/len(times)-t0
    val("delta_time_ns",dt);val("time_derived_proper_ctau_mm",C_MM_PER_NS*dt/gamma)
    if dt < -LIMITS["time_ns"]: flags.add("backward_tau_time")
    if abs(dt)<=LIMITS["time_ns"]: flags.add("coincident_tau_time")
    if leg["flight_mm"] is not None:
        val("flight_time_residual_mm",leg["flight_mm"]-C_MM_PER_NS*dt*mom/p4(root)[3])
