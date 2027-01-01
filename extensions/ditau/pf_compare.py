"""Compare EFZero with neutral-cluster proxies constructed from stored PFAlpha candidates.

Run on the same public detector files, charged constituents and beam tags. No
external generator input or reconstruction ledger is needed. All errors refer
to the *sum* of stable neutrinos from both tau decays in the lab. Output is
aggregate only and each beam/optics setting is evaluated separately.
"""
import argparse
import csv
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import json
from functools import lru_cache
from math import fsum, hypot, isfinite, sqrt
from pathlib import Path

import numpy as np

from . import pf, reader, samples, truth
from .run import source

VARIANTS = ("efzero", "pfalpha_ecal_proxy", "pfalpha_ecal_hcal_proxy")
ALPHA_FIELDS = ("alpha_ecal_neutral_p4", "alpha_neutral_p4")
CHANNELS = ("ee", "emu", "mumu", "eh", "muh", "hh", "unresolved")
TYPE = {"component_order": ["px", "py", "pz", "E"], "unit": "GeV",
        "reference": "Sum of generator-stable neutrino four-vectors in the two tau decay trees",
        "detector_inputs": "Same charged particles, tagger/recoil selection and nominal beams for all three estimators",
        "efzero": "Stored charged particles and unmatched neutral ECAL candidates (photon hypothesis)",
        "pfalpha_ecal_proxy": "Replace the entire EFZero neutral sum by massless projections of selected PFAlpha neutral-candidate ECAL remnant clusters",
        "pfalpha_ecal_hcal_proxy": "Replace the entire EFZero neutral sum by massless projections of selected PFAlpha neutral-candidate ECAL and HCAL remnant clusters",
        "remnant_hit_sharing": "Paired events split by whether two distinct linked remnant clusters have any shared (collectionID,index) calorimeter hit. Shared hits can also arise from legitimate shower splitting.",
        "neutral_hadron": "Paired events with any generator-stable K_L0, neutron or antineutron descended from either tau. Used only to subdivide diagnostics.",
        "selection": "All three estimates valid, a unique double tag and valid generator neutrinos; no tau reconstruction or PID selection",
        "vector_error": "Euclidean norm of measured minus true neutrino transverse vector",
        "magnitude_error": "Absolute difference of measured and true neutrino transverse magnitudes",
        "paired_delta": "Alternative minus EFZero per-event error. Negative mean favours the alternative",
        "uncertainty": "One MC standard error of the paired mean within one setting. Paired optics are never pooled.",
        "quantiles": "Linear sample quantiles. All finite residuals retained without overflow clipping."}


def valid(v):
    return v is not None and len(v) == 4 and all(isfinite(x) for x in v)


def errors(missing, target):
    return (hypot(missing[0]-target[0], missing[1]-target[1]),
            abs(hypot(*missing[:2])-hypot(*target[:2])))


def differences(baseline_missing, target, alpha):
    """Every central constituent enters with a minus sign in missing momentum."""
    if alpha["status"] != "ok" or not all(valid(v) for v in (
        baseline_missing, target, alpha["efzero_neutral_p4"], *(alpha[k] for k in ALPHA_FIELDS)
    )):
        raise ValueError("comparison requires finite four-vectors and usable PFAlpha relations")
    zero = alpha["efzero_neutral_p4"]
    alternatives = [tuple(fsum((ref, z, -a)) for ref, z, a in zip(
        baseline_missing, zero, alpha[field], strict=True)) for field in ALPHA_FIELDS]
    return tuple(errors(x, target) for x in (baseline_missing, *alternatives))


def dist(x):
    if not len(x):
        return {"mean":None, "median":None, "p90":None, "p95":None}
    q = np.quantile(x, [.5,.9,.95])
    return dict(mean=float(np.mean(x)), median=float(q[0]), p90=float(q[1]), p95=float(q[2]))


def paired(zero, other):
    d = np.asarray(other) - np.asarray(zero)
    return dict(mean_delta=float(np.mean(d)) if len(d) else None,
                se_mean_delta=float(np.std(d,ddof=1)/sqrt(len(d))) if len(d)>1 else None,
                improved=int(np.sum(d < -1e-9)), same_within_1e_9=int(np.sum(np.abs(d)<=1e-9)),
                worsened=int(np.sum(d > 1e-9)))


def metrics(rows):
    """Each event contributes the two loss functions for all three estimators."""
    arr = np.asarray(rows, dtype=float).reshape(-1,len(VARIANTS),2)
    n = arr.shape[0]
    if not np.isfinite(arr).all():
        raise ValueError("nonfinite paired loss")
    result = {"paired_events":n}
    for j, metric in enumerate(("vector_error_GeV","magnitude_error_GeV")):
        result[metric] = {}
        for i, variant in enumerate(VARIANTS):
            output = dist(arr[:,i,j])
            if i:
                output["paired_vs_efzero"] = paired(arr[:,0,j],arr[:,i,j])
            result[metric][variant] = output
    return result


def select_rows(name, chunks):
    if len(set(chunks)) != len(chunks) or not chunks or any(c < 0 or c >= 100 for c in chunks):
        raise ValueError("choose distinct production chunks in 0..99")
    rows = samples.select(name, protocol="https")["files"]
    return [row for row in rows if int(row["url"].rsplit("/",1)[-1].split(".")[1]) in chunks]


def neutral_hadron_group(t):
    """Stable K_L, neutron or antineutron from either tau; exclude material descendants."""
    if t.get("status") != "ok":
        return "unresolved"
    species = (int(pdg) for sign in ("tau_minus","tau_plus")
               for pdg, count in t[sign]["visible_pdg_counts"].items() if count)
    return "present" if any(abs(p) in (130,2112) for p in species) else "absent"


@lru_cache(maxsize=1)
def public_receipts():
    """These public-file fingerprints also underlie the independent GEN audit."""
    path = Path(__file__).with_name("gen_validation") / "files.csv"
    with path.open(newline="") as f:
        return {r["url"]:(r["sha256"],int(r["events"])) for r in csv.DictReader(f)}


def file_summary(task):
    from .pf_alpha import read_events
    sample,row,cache,stage,step = task
    beam_e,beam_p,_ = samples.SAMPLES[sample]
    counts, diag = Counter(), Counter()
    channels = defaultdict(Counter)
    rows = defaultdict(list)
    neutral_groups, sharing = defaultdict(list), defaultdict(list)
    expected = public_receipts().get(row["url"])
    with source(row, cache, stage) as (location, sha):
        if sha is not None and expected and expected[0] != sha:
            raise ValueError("public input content differs from the checked detector audit")
        ev = reader.iter_events(location, step_size=step, proton_beam_energy=beam_p, calo=False)
        for n,(e,a) in enumerate(zip(ev, read_events(location, step_size=step), strict=True)):
            if not n == e["entry"] == a["entry"]:
                raise ValueError("unaligned PFAlpha and reference read")
            t = truth.classify(e["particles"], allow_slight_vertex=True)
            channel = t["channel"] or "unresolved"
            if channel not in CHANNELS:
                raise ValueError("unknown truth channel")
            ref = pf.pf_balance(e, beam_e, beam_p)
            flags = Counter(events=1)
            flags["efzero_status/"+ref["status"]] = 1
            flags["alpha_status/"+a["status"]] = 1
            diag.update(a["counts"])
            # Cross-check that the exact EFZero neutrals being replaced are the
            # same ones as in the baseline, independently summed in the two readers.
            if a["status"] == "ok":
                z = a["efzero_neutral_p4"]
                neutral = [pf._p4(p) for p in e["neutral"]]
                if all(x is not None for x in neutral) and (not valid(z) or any(
                        abs(fsum(v[j] for v in neutral)-z[j]) > 1e-6 for j in range(4))):
                    raise ValueError("PFAlpha and baseline readers disagree on the EFZero neutral sum")
            if not valid(t.get("invisible_p4")):
                flags["missing_neutrino_target"] = 1
            if ref["status"] == "double_tag" and valid(t.get("invisible_p4")):
                flags["efzero_and_truth"] = 1
                if a["status"] == "ok":
                    loss = differences(ref["missing_p4"],t["invisible_p4"],a)
                    rows[channel].append(loss)
                    neutral_groups[neutral_hadron_group(t)].append(loss)
                    sharing["shared" if a["counts"].get("events_with_shared_hits") else "no_shared"].append(loss)
                    flags["paired"] = 1
            counts.update(flags)
            channels[channel].update(flags)
    if not counts["events"] or (expected and counts["events"] != expected[1]):
        raise ValueError("empty input or incorrect number of public detector entries")
    return sample,counts,channels,diag,rows,neutral_groups,sharing


def compare(*, cache=None, stage=False, chunks=(0,), jobs=1, step=250):
    if jobs <= 0 or step <= 0 or (cache is not None and stage):
        raise ValueError("invalid cache/staging, jobs or step size")
    tasks = [(s,r,cache,stage,step) for s in samples.SAMPLES for r in select_rows(s,chunks)]
    collected = {s: dict(counts=Counter(), channels=defaultdict(Counter), diag=Counter(),
                         rows=defaultdict(list), neutral_groups=defaultdict(list), sharing=defaultdict(list), n_files=0) for s in samples.SAMPLES}
    pool = ProcessPoolExecutor(max_workers=jobs) if jobs>1 else None
    try:
        for name,counts,channels,diag,rows,neutral_groups,sharing in (pool.map(file_summary,tasks) if pool else map(file_summary,tasks)):
            d=collected[name]
            d["n_files"]+=1
            d["counts"].update(counts)
            d["diag"].update(diag)
            for c, cc in channels.items():
                d["channels"][c].update(cc)
            for k, rr in sharing.items():
                d["sharing"][k].extend(rr)
            for k, rr in neutral_groups.items():
                d["neutral_groups"][k].extend(rr)
            for c, rr in rows.items():
                d["rows"][c].extend(rr)
    finally:
        if pool:
            pool.shutdown(cancel_futures=True)
    output = {}
    for name,d in collected.items():
        all_rows=[r for c in CHANNELS for r in d["rows"][c]]
        if d["counts"]["paired"] != len(all_rows) or sum(map(len,d["neutral_groups"].values())) != len(all_rows):
            raise ValueError("unreconciled paired event count")
        if sum(map(len, d["sharing"].values())) != len(all_rows):
            raise ValueError("unreconciled sharing categories")
        output[name] = dict(files=d["n_files"], counts=dict(d["counts"]), detector_counts=dict(d["diag"]),
                            all_channels=metrics(all_rows),
                            remnant_hit_sharing={k:metrics(d["sharing"][k]) for k in ("shared","no_shared")},
                            neutral_hadron={k:metrics(d["neutral_groups"][k]) for k in ("absent","present")},
                            channels={
                                c:dict(counts=dict(d["channels"][c]),**metrics(d["rows"][c]))
                                for c in CHANNELS if d["channels"][c]["events"]})
    return dict(schema=1, catalogue_commit=samples.COMMIT, source_chunks=sorted(chunks),
                definitions=TYPE, samples=output)


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--chunks",nargs="+",type=int,default=[0],
                   help="chunk numbers across all ten runs per optics; 0 reproduces the pilot")
    p.add_argument("--jobs",type=int,default=1)
    p.add_argument("--step-size",type=int,default=250)
    group=p.add_mutually_exclusive_group()
    group.add_argument("--cache",type=Path,help="staged public detector files indexed by public basename")
    group.add_argument("--stage",action="store_true",help="download one full HTTPS input at a time per worker")
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args(argv)
    if a.out.exists():
        p.error("choose a fresh output file")
    result=compare(cache=a.cache,stage=a.stage,chunks=a.chunks,jobs=a.jobs,step=a.step_size)
    a.out.parent.mkdir(parents=True,exist_ok=True)
    with a.out.open("x") as f:
        json.dump(result,f,indent=2,sort_keys=True,allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
