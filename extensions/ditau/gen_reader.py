"""Independent generator-only PODIO audit reader.

Rebuild ancestry from daughter ObjectIDs; compare the resulting graph to the
stored parent relations. This module does not import the analysis event reader,
truth classifier, association/link collections or any detector collection.
"""
from collections import Counter
from math import fsum, hypot, sqrt

import awkward as ak
import uproot


LAB = "MCParticles"
HEADON = "MCParticlesHeadOnFrameNoBeamFX"
CREATED_IN_SIMULATION = 1 << 30  # edm4hep::MCParticle::BITCreatedInSimulation


def _table(root):
    rows = root["podio_metadata"]["events___CollectionTypeInfo"].array(entry_stop=1)[0].to_list()
    by_name = {r["name"]: r["collectionID"] for r in rows}
    if len(by_name) != len(rows) or len(set(by_name.values())) != len(rows):
        raise ValueError("Nonunique PODIO collection table")
    return by_name


def _frame(read, c, cid):
    status = read(c + ".generatorStatus")
    sim = read(c + ".simulatorStatus")
    keep = (status != 0) & ((sim & CREATED_IN_SIMULATION) == 0)
    n_source = ak.num(status, axis=1).to_list()
    n_gen_sim = ak.sum((status != 0) & ((sim & CREATED_IN_SIMULATION) != 0), axis=1).to_list()
    values = {"source_index": ak.local_index(status)[keep], "status": status[keep],
              "simulator_status": sim[keep]}
    for old, new in (("PDG","pdg"), ("vertex","vertex"), ("endpoint","endpoint"),
                     ("time","time"), ("mass","mass"), ("charge","charge"), ("momentum","mom")):
        values[new] = read(c + "." + old)[keep]
    relations = {}
    for name in ("daughters", "parents"):
        values[name+"_begin"] = read(c+"."+name+"_begin")[keep]
        values[name+"_end"] = read(c+"."+name+"_end")[keep]
        last = ak.fill_none(ak.max(values[name+"_end"], axis=1), 0)
        index = read("_"+c+"_"+name+".index")
        target = read("_"+c+"_"+name+".collectionID")
        if ak.any(ak.num(target,axis=1) != ak.num(index,axis=1)):
            raise ValueError(f"Unequal {c} {name} ObjectID component lengths")
        select = ak.local_index(index) < last[:, None]
        relations[name] = ak.zip({"idx":index[select], "id":target[select]}).to_list()
    records = ak.zip(values, depth_limit=2).to_list()
    for iev, row in enumerate(records):
        remap = {p["source_index"]: i for i,p in enumerate(row)}
        daughters = [set() for p in row]
        parents = [set() for p in row]
        for i, p in enumerate(row):
            p.update({"p"+k: p["mom"][k] for k in "xyz"})
            del p["mom"]
            for v in ("vertex","endpoint"):
                p[v] = [p[v][k] for k in "xyz"]
            for name, container in (("daughters", daughters), ("parents", parents)):
                a, b = p.pop(name+"_begin"), p.pop(name+"_end")
                links = relations[name][iev]
                if not 0 <= a <= b <= len(links):
                    raise ValueError(f"Out-of-bounds {c} {name} offsets at object {i}")
                for ref in links[a:b]:
                    idx = ref["idx"]
                    if ref["id"] != cid or not 0 <= idx < n_source[iev]:
                        raise ValueError(f"Invalid {c} {name} ObjectID at object {i}")
                    if idx not in remap:
                        if name == "parents":
                            raise ValueError("Generator particle has a simulator-only parent")
                        continue  # GEANT daughters of a generator-stable particle
                    j = remap[idx]
                    if j in container[i] or j == i:
                        raise ValueError(f"Duplicate or self {name} relation at object {i}")
                    container[i].add(j)
        # Build ancestry independently from the daughter relation and compare.
        derived = [set() for p in row]
        for i, ds in enumerate(daughters):
            for j in ds:
                derived[j].add(i)
        if derived != parents:
            raise ValueError(f"Inconsistent {c} MC parent/daughter graph")
        # A reciprocal graph can still contain a cycle. Generator ancestry
        # permits several parents but it must have a topological ordering.
        degree = [len(links) for links in derived]
        stack = [i for i,d in enumerate(degree) if not d]
        visited = 0
        while stack:
            i = stack.pop()
            visited += 1
            for j in daughters[i]:
                degree[j] -= 1
                if degree[j] == 0:
                    stack.append(j)
        if visited != len(row):
            raise ValueError(f"Cyclic {c} generator ancestry")
        for i, p in enumerate(row):
            p["parents"], p["daughters"] = sorted(derived[i]), sorted(daughters[i])
    counts = [dict(total=n, kept=len(row), created_with_nonzero_status=s)
              for n,row,s in zip(n_source,records,n_gen_sim,strict=True)]
    return records, counts


def _header(read):
    fields = {n: read("EventHeader."+n).to_list() for n in
              ("eventNumber","runNumber","weight","weights_begin","weights_end")}
    weights = read("_EventHeader_weights").to_list()
    out = []
    for j, vec in enumerate(weights):
        if any(len(col[j]) != 1 for col in fields.values()):
            raise ValueError("Expected one EventHeader per event")
        entry = {n: col[j][0] for n,col in fields.items()}
        a,b = entry.pop("weights_begin"), entry.pop("weights_end")
        if not 0 <= a <= b <= len(vec):
            raise ValueError("Invalid EventHeader weight vector offsets")
        out.append(dict(event=entry["eventNumber"], run=entry["runNumber"], weight=entry["weight"],
                        weights=vec[a:b]))
    return out


def _unique(objects, predicate):
    items = [p for p in objects if predicate(p)]
    return items[0] if len(items) == 1 else None


def _quantities(row):
    """Select physical identities within ONE frame; never zip particles across frames."""
    def pv(p):
        v = (p["px"],p["py"],p["pz"])
        return (*v, hypot(*v,p["mass"]))
    def norm(terms):
        weighted = [[w*x for x in pv(p)] for w,p in terms]
        x,y,z,e = map(fsum, zip(*weighted))
        return e*e-(x*x+y*y+z*z)
    e,p = [_unique(row, lambda a: a["status"]==4 and a["pdg"]==pdg) for pdg in (11,2212)]
    def parents_with(particle, ancestor):
        return ancestor is not None and any(row[i] is ancestor for i in particle["parents"])
    ep = _unique(row, lambda a: a["status"] == 1 and a["pdg"] == 11 and parents_with(a,e))
    pp = _unique(row, lambda a: a["status"] == 1 and a["pdg"] == 2212 and parents_with(a,p))
    tm,tp = [_unique(row, lambda a: a["status"]==2 and a["pdg"]==pdg) for pdg in (15,-15)]
    return dict(mass_tautau_GeV=sqrt(max(0.,norm(((1,tm),(1,tp))))) if tm and tp else None,
                s_GeV2=norm(((1,e),(1,p))) if e and p else None,
                q2_GeV2=-norm(((1,e),(-1,ep))) if e and ep else None,
                W2_GeV2=norm(((1,e),(1,p),(-1,ep))) if e and p and ep else None,
                t_GeV2=norm(((1,p),(-1,pp))) if p and pp else None,
                electron_beam_pt_GeV=hypot(e["px"],e["py"]) if e else None,
                proton_beam_pt_GeV=hypot(p["px"],p["py"]) if p else None)


def frame_check(lab, head):
    lab_values = _quantities(lab)
    if head is None:
        return dict(lab=lab_values, headon=None, delta=None, same_particle_content=None)
    head_values = _quantities(head)
    delta = {k:head_values[k]-v if v is not None and head_values[k] is not None else None
             for k,v in lab_values.items() if "_beam_pt" not in k}
    def species(row):
        return Counter((p["status"],p["pdg"]) for p in row)
    return dict(lab=lab_values,headon=head_values,delta=delta,same_particle_content=species(lab)==species(head))


def iter_gen_events(url, step_size=250):
    """Yield generator-only rows. Production units are GeV, mm and ns.

    Header IDs are recorded verbatim, even if sentinels. File URL and entry
    disambiguate events. Head-on vertices and times were copied by the upstream
    transform and must not be used to infer independent lifetimes.
    """
    if type(step_size) != int or step_size <= 0:
        raise ValueError("step_size must be a positive event count")
    options = {"client_kwargs":{"trust_env":True}} if str(url).startswith("https://") else {}
    with uproot.open(url,object_cache=None,array_cache=None,**options) as root:
        events = root["events"]
        names = _table(root)
        collections = set(events.keys(recursive=False))
        for start in range(0,events.num_entries,step_size):
            stop = min(events.num_entries,start+step_size)
            def read(field):
                return events[field].array(entry_start=start,entry_stop=stop)
            particles, counts = _frame(read,LAB,names[LAB])
            head = (_frame(read,HEADON,names[HEADON])[0] if HEADON in collections
                    else [None]*(stop-start))
            header = _header(read) if "EventHeader" in collections else [None]*(stop-start)
            for j,row in enumerate(particles):
                yield dict(entry=start+j,particles=row,headon_particles=head[j],header=header[j],
                           counts=counts[j],frame_check=frame_check(row, head[j]))
