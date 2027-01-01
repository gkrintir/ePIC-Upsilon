"""Pair original HepMC3 high-acceptance/divergence source events by run and event.

Check ordered IDs and signed parent/child vertex links before comparing aligned
particles. Differences in a stored four-vector under two beam optics are expected;
use Lorentz scalar products with four reference particles to compare kinematics.
Inputs are streamed in chunks. No detector or transport product is read.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
from collections import Counter
import json
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

TOL = 1.0e-7  # GeV^2, absolute; also record the maximum actually observed
ROLES = ((11, 4), (2212, 4), (15, 2), (-15, 2))
COLS = [
    "event_number",
    "particles.pid",
    "particles.status",
    "links1",
    "links2",
    "momentum_unit",
    "length_unit",
    *["particles.momentum.m_v" + str(i) for i in range(1, 5)],
]


def _records(t, start, stop):
    d = {k: t[k].array(entry_start=start, entry_stop=stop) for k in COLS}
    if not ak.all(d["momentum_unit"] == 1) or not ak.all(d["length_unit"] == 0):
        raise ValueError("Expected GEV/MM")
    return d


def _fingerprints(d):
    pid = d["particles.pid"]
    st = d["particles.status"]
    sizes = ak.to_numpy(ak.num(pid))
    n = len(pid)
    event = np.repeat(np.arange(n), sizes)
    coords = np.stack([ak.to_numpy(ak.flatten(d[k])) for k in COLS[-4:]], axis=1)
    if not np.all(np.isfinite(coords)):
        raise ValueError("Nonfinite HepMC momentum")
    p = ak.to_numpy(ak.flatten(pid))
    s = ak.to_numpy(ak.flatten(st))
    ref = []
    for code, status in ROLES:
        mask = (p == code) & (s == status)
        if not np.all(np.bincount(event[mask], minlength=n) == 1):
            raise ValueError("Ambiguous beam/tau identity")
        ref.append(coords[mask][event])

    # Four products per particle. The fifth is its signed mass squared.
    def dot(a, b):
        return a[:, 3] * b[:, 3] - np.sum(a[:, :3] * b[:, :3], axis=1)

    scalars = np.column_stack([dot(coords, x) for x in ref] + [dot(coords, coords)])
    # Complete hard scattering here comprises beam e,p, gamma*, scattered e,p,
    # and tau pair. Locate the recoil e,p from the corresponding beam endpoints.
    eq = ak.to_numpy(ak.flatten(ak.local_index(pid))) + 1
    beam_e = eq[(p == 11) & (s == 4)]
    beam_p = eq[(p == 2212) & (s == 4)]
    nlinks = ak.to_numpy(ak.num(d["links1"]))
    link_ev = np.repeat(np.arange(n), nlinks)
    a = ak.to_numpy(ak.flatten(d["links1"]))
    b = ak.to_numpy(ak.flatten(d["links2"]))

    def end(role):
        mask = (a == role[link_ev]) & (b < 0)
        if not np.all(np.bincount(link_ev[mask], minlength=n) == 1):
            raise ValueError("Missing beam end")
        return b[mask]

    ve, vp = end(beam_e), end(beam_p)
    ix = b > 0
    po = (np.cumsum(sizes) - sizes)[link_ev[ix]]
    if np.any(b[ix] > sizes[link_ev[ix]]):
        raise ValueError("Invalid HepMC link index")
    node = po + b[ix] - 1
    lel = link_ev[ix]
    h = np.isin(p, [-15, 15]) & (s == 2) | ((p == 2212) | (p == 11)) & (s == 4)
    related = (
        (p[node] == 11) & (s[node] == 1) & (a[ix] == ve[lel])
        | (p[node] == 2212) & (s[node] == 1) & (a[ix] == vp[lel])
        | (p[node] == 22) & (s[node] == 13) & (a[ix] == ve[lel])
    )
    h[node[related]] = True
    if not np.all(np.bincount(event[h], minlength=n) == 7):
        raise ValueError("Expected seven hard-process entries")
    return event, p, s, scalars, h


def compare(job):
    run, base_a, base_b = job
    paths = []
    for base in (base_a, base_b):
        matches = list(Path(base).glob(f"*_{run}.hepmc3.tree.root"))
        if len(matches) != 1:
            raise ValueError(
                "Expected exactly one original input for this run in each directory"
            )
        paths.append(matches[0])
    counts = Counter()
    seen_events = set()
    maxima = np.zeros(2)
    exception_pids = Counter()
    with uproot.open(paths[0], array_cache=None) as fa, uproot.open(
        paths[1], array_cache=None
    ) as fb:
        ta, tb = fa["hepmc3_tree"], fb["hepmc3_tree"]
        if ta.num_entries != tb.num_entries:
            raise ValueError("Different source lengths")
        for i in range(0, ta.num_entries, 5000):
            a, b = (_records(t, i, min(ta.num_entries, i + 5000)) for t in (ta, tb))
            if not ak.all(a["event_number"] == b["event_number"]):
                raise ValueError("Mismatched event numbers")
            ids = a["event_number"].to_list()
            if len(set(ids)) != len(ids) or seen_events.intersection(ids):
                raise ValueError("Duplicate event number within a source run")
            seen_events.update(ids)
            # Require structural equality before using raw order to identify
            # particles and vertices. Abort instead of silently realigning.
            for key in ("particles.pid", "particles.status", "links1", "links2"):
                if not ak.almost_equal(
                    a[key], b[key], rtol=0, atol=0, check_parameters=False
                ):
                    raise ValueError(f"Unaligned source graph {key} at {i}")
            ev, pdg, st, coords, hard = _fingerprints(a)
            coords_b = _fingerprints(b)[3]
            dif = np.max(np.abs(coords - coords_b), axis=1)
            n = len(a["event_number"])
            dh = np.zeros(n)
            da = np.zeros(n)
            np.maximum.at(dh, ev[hard], dif[hard])
            np.maximum.at(da, ev, dif)
            if len(dif):
                maxima = np.maximum(maxima, [dh.max(), da.max()])
            counts["paired_event_and_graph"] += n
            counts["hard_agree"] += int((dh <= TOL).sum())
            counts["all_particle_invariants_agree"] += int((da <= TOL).sum())
            counts["particles_compared"] += len(pdg)
            exception_pids.update(map(str, pdg[dif > TOL].tolist()))
    return dict(
        counts=dict(counts),
        max_delta_hard_GeV2=float(maxima[0]),
        max_delta_all_GeV2=float(maxima[1]),
        exceptional_particles=dict(exception_pids),
    )


def combined(runs):
    return dict(
        tolerance_GeV2=TOL,
        run_pairs=len(runs),
        totals=dict(sum((Counter(r["counts"]) for r in runs), Counter())),
        max_delta_hard_GeV2=max(r["max_delta_hard_GeV2"] for r in runs),
        max_delta_all_GeV2=max(r["max_delta_all_GeV2"] for r in runs),
        exceptional_particles=dict(
            sum((Counter(r["exceptional_particles"]) for r in runs), Counter())
        ),
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--hiacc", type=Path, required=True)
    p.add_argument("--hidiv", type=Path, required=True)
    p.add_argument("--runs", nargs="+", type=int, default=list(range(10)))
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--jobs", type=int, default=2)
    a = p.parse_args()
    if a.jobs < 1 or len(set(a.runs)) != len(a.runs) or min(a.runs) < 0:
        p.error("Invalid jobs/runs")
    with ProcessPoolExecutor(a.jobs) as pool:
        runs = list(pool.map(compare, [(j, a.hiacc, a.hidiv) for j in a.runs]))
    result = combined(runs)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
