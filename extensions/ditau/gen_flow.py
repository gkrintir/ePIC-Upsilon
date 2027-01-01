"""Independent generator event-wide missing momentum and hard-vertex audit.

The inclusive sum uses every generator-status-1 particle, without a tau
classification, an acceptance cut or a detector collection.
"""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import json
import math
from pathlib import Path

import numpy as np

from .gen_reader import iter_gen_events
from .run import digest
from .samples import SAMPLES


NEUTRINOS = {12,14,16,18}
TOL = .001  # GeV, same reporting threshold as the main exclusive audit


def vector(p):
    px,py,pz,m = (p[k] for k in ("px","py","pz","mass"))
    # EDM can store the signed mass of a virtual photon.
    e2 = math.fsum((px*px,py*py,pz*pz,m*abs(m)))
    if e2<0 or not math.isfinite(e2):
        raise ValueError("invalid generator momentum or signed mass")
    return (px,py,pz,math.sqrt(e2))


def linear(terms):
    values=list(terms)
    return tuple(math.fsum(w*v[k] for w,v in values) for k in range(4))


def m2(v):
    return math.fsum((v[3]**2,-v[0]**2,-v[1]**2,-v[2]**2))


def flow(particles):
    out = {"flags": [], "metrics": {}}
    g=particles
    def unique(pdg,status,parent=None):
        xs=[i for i,p in enumerate(g) if p["pdg"]==pdg and p["status"]==status
            and (parent is None or parent in p["parents"])]
        return xs[0] if len(xs)==1 else None
    k,P=unique(11,4),unique(2212,4)
    beams=[i for i,p in enumerate(g) if p["status"]==4]
    if k is None or P is None or len(beams)!=2:
        out["flags"].append("nonunique_or_additional_incident_particles")
        return out
    s=[i for i,p in enumerate(g) if p["status"]==1]
    if not s:
        out["flags"].append("empty_final_state")
        return out
    nu={i for i in s if abs(g[i]["pdg"]) in NEUTRINOS}
    inc=linear((1,vector(g[i])) for i in beams)
    observed=linear((1,vector(g[i])) for i in s if i not in nu)
    invisible=linear((1,vector(g[i])) for i in nu)
    missing=linear(((1,inc),(-1,observed)))
    difference=linear(((1,missing),(-1,invisible)))
    def components(name,v):
        for axis,x in zip(("px","py","pz","E"),v,strict=True):
            out["metrics"][name+"_"+axis]=x
        out["metrics"][name+"_maxabs"]=max(map(abs,v))
    components("missing_minus_nu",difference)
    out["metrics"]["missing_minus_nu_pt"]=math.hypot(*missing[:2])-math.hypot(*invisible[:2])
    out["metrics"]["missing_minus_nu_mass2"]=m2(missing)-m2(invisible)
    ap = lambda i: set(g[i]["parents"])
    roots = {i for i,p in enumerate(g) if abs(p["pdg"])==15 and not any(g[j]["pdg"]==p["pdg"] for j in ap(i))}
    # Explicitly check that *every* stable neutrino belongs to one signed tau
    # and that every other stable particle outside their trees is a beam recoil.
    if sorted(g[i]["pdg"] for i in roots)!=[-15,15]:
        out["flags"].append("nonunique_tau_roots")
        return out
    def origin(i):
        stack=list(ap(i)); seen=set(); hits=set()
        while stack:
            a=stack.pop()
            if a in roots:
                hits.add(a)
            elif a not in seen:
                stack.extend(ap(a))
            seen.add(a)
        return hits
    ancestors = {i:origin(i) for i in s}
    if any(len(ancestors[i])!=1 for i in nu):
        out["flags"].append("neutrino_outside_unique_tau_tree")
    if not nu:
        out["flags"].append("no_stable_neutrino")
    k1,p1,q=unique(11,1,k),unique(2212,1,P),unique(22,13,k)
    if k1 is None or p1 is None:
        out["flags"].append("missing_unique_beam_recoils")
        return out
    if {i for i in s if not ancestors[i]}!={k1,p1}:
        out["flags"].append("unexpected_non_tau_final_state")
    if any(len(ancestors[i])>1 for i in s):
        out["flags"].append("shared_terminal_ancestor")
    if q is None:
        out["flags"].append("missing_unique_generator_virtual_photon")
        return out
    qlep=linear(((1,vector(g[k])),(-1,vector(g[k1]))))
    qrecord=vector(g[q])
    # One residual per site, with a common outgoing-minus-incoming convention.
    components("electron_vertex",linear(((1,qrecord),(-1,qlep))))
    components("hadron_vertex",linear([(1,vector(g[p1])),(-1,vector(g[P])),(-1,qrecord)]
                                      +[(1,vector(g[i])) for i in roots]))
    lepton_q2, stored_q2 = -m2(qlep), -g[q]["mass"]*abs(g[q]["mass"])
    out["metrics"]["Q2_record_minus_electron"] = stored_q2 - lepton_q2
    if (lepton_q2 >= .01) != (stored_q2 >= .01):
        out["flags"].append("Q2_cut_0p01_classification_differs")
    return out


def inspect_file(spec):
    sample, row, cache=spec
    url=row["url"]; path=Path(cache)/url.split("/")[-1]
    if path.stat().st_size!=row["bytes"] or digest(path)!=row["sha256"]:
        raise ValueError("input integrity failure: "+str(path))
    flags=Counter(); vals={}; exceeded=0; n=0
    for event in iter_gen_events(str(path),step_size=500):
        item=flow(event["particles"]); n+=1; flags.update(item["flags"])
        for k,x in item["metrics"].items():
            vals.setdefault(k,[]).append(x)
        exceeded += item["metrics"].get("missing_minus_nu_maxabs",0)>TOL
    if n!=row["events"]:
        raise ValueError("unexpected event count: "+str(path))
    return sample,n,flags,vals,exceeded


def run(audit, cache, jobs):
    from .gen_validate import read_audit
    src=read_audit(audit)
    if not src.get("samples") or set(src["samples"]) - set(SAMPLES):
        raise ValueError("expected a generator receipt for named ditau beam and optics settings")
    tasks=[(sample,{"url":r["url"],"bytes":r["size"],"events":r["events"],"sha256":r["sha256"]},cache)
           for sample,s in src["samples"].items() for r in s["files"]]
    by={s:{"events":0,"files":0,"flags":Counter(),"metrics":{},"above_tolerance_count":0} for s in src["samples"]}
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        for sample,n,flags,metrics,exceeded in pool.map(inspect_file,tasks):
            d=by[sample];d["events"]+=n;d["files"]+=1;d["flags"].update(flags)
            d["above_tolerance_count"] += exceeded
            for k,v in metrics.items():
                d["metrics"].setdefault(k,[]).extend(v)
    for s,d in by.items():
        for k,v in d["metrics"].items():
            arr=np.array(v)
            d["metrics"][k]={"n":len(v),"max_abs":float(np.max(abs(arr))),"median":float(np.median(arr)),
                              "q95_abs":float(np.quantile(abs(arr),.95))}
    return {"units":"GeV for four-vector and pT residuals, GeV squared for Q2 or mass2",
            "component_tolerance_GeV":TOL,"Q2_boundary_GeV2":.01,"samples":by}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--audit",type=Path,required=True,help="generator audit with its companion input inventory")
    p.add_argument("--cache",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True,help="new aggregate JSON, with no per-file or per-event records")
    p.add_argument("--jobs",type=int,default=2)
    a=p.parse_args()
    if a.out.exists(): p.error("choose a fresh output path")
    result=run(a.audit,a.cache,a.jobs)
    a.out.parent.mkdir(parents=True,exist_ok=True)
    with a.out.open("x") as dest:
        json.dump(result,dest,indent=2,allow_nan=False); dest.write("\n")


if __name__=="__main__":
    main()
