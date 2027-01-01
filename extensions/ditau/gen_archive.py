"""Census of complete, original HepMC3 ROOT input files before detector simulation.

The normal source comparison matches individual entries to RECO. This scan instead
visits *all* entries of each provided production input. It uses the latest ROOT
tree cycle, signed HepMC3 particle/vertex links, and the stored four-momentum
including energy. No detector or EDM4hep collection participates.
"""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

from .samples import SOURCE, inventory

# Reference compressed archive hashes. A scan of an extracted member computes
# its own SHA-256 separately and does not authenticate an external archive.
ARCHIVES = {
    "exclusive-Upsilon1S-Ditau": (
        3109661861,
        "1bdd7ff2d0072a3dffaa8bcb459122d080cb6424131a6006dadd0eb7cbe45a7d",
    ),
    "exclusive-Upsilon1S-hiacc-Ditau": (
        3108938261,
        "6c8d08f4d18b2accbe84b9edee3d7bb3354bbb17380fc0cd365480e89f8f8887",
    ),
    "exclusive-Upsilon1S-hidiv-Ditau": (
        3110781158,
        "752accee9ed13ed5bb27cd5ce3c600475fdf2d10f3685a7ed53ac3c62202c81b",
    ),
}


def identify(names):
    names = list(names)
    if not names or len(set(names)) != len(names):
        raise ValueError("expected distinct original generator file names")
    for sample, entries in inventory().items():
        runs = {run + ".hepmc3.tree.root" for _, _, run in entries}
        if set(names) <= runs:
            return sample, sorted(runs)
    raise ValueError("expected members of a single production in the pinned catalogue")


def _flat(v):
    return ak.to_numpy(ak.flatten(v))


def _offsets(n):
    return np.cumsum(n, dtype=np.int64) - n


def _roles(links1, links2, nparts, nvertices):
    """Flatten HepMC graph endpoints, using −1 for a missing vertex of a particle."""
    nlinks = ak.to_numpy(ak.num(links1))
    if not np.array_equal(nlinks, ak.to_numpy(ak.num(links2))):
        raise ValueError("unaligned HepMC links")
    ev = np.repeat(np.arange(len(nparts)), nlinks)
    p, q = _flat(links1), _flat(links2)
    incoming = (p > 0) & (q < 0)  # particle -> end vertex
    outgoing = (p < 0) & (q > 0)  # production vertex -> particle
    if not np.all(incoming | outgoing):
        raise ValueError("malformed signed HepMC link")
    prod, end = (np.full(int(sum(nparts)), -1, dtype=np.int64) for _ in range(2))
    po, vo = _offsets(nparts), _offsets(nvertices)
    for which, pi, vi, mask in (
        (end, p - 1, -q - 1, incoming),
        (prod, q - 1, -p - 1, outgoing),
    ):
        e = ev[mask]
        if np.any(pi[mask] >= nparts[e]) or np.any(vi[mask] >= nvertices[e]):
            raise ValueError("invalid HepMC link index")
        pid = pi[mask] + po[e]
        if np.unique(pid).size != pid.size:
            raise ValueError("duplicate HepMC particle endpoint")
        which[pid] = vi[mask] + vo[e]
    return prod, end


class Census:
    def __init__(self):
        self.counts = Counter()
        self.ranges = {}
        self.flag_examples = {}
        self.event_ids = set()

    def extrema(self, name, a):
        if not len(a):
            return
        if not np.all(np.isfinite(a)):
            raise ValueError("nonfinite HepMC field: " + name)
        lo, hi = float(a.min()), float(a.max())
        previous = self.ranges.get(name)
        self.ranges[name] = (
            [lo, hi]
            if previous is None
            else [min(previous[0], lo), max(previous[1], hi)]
        )

    def flag(self, name, mask, events, examples=5):
        self.counts[name] += int(mask.sum())
        if np.any(mask):
            dest = self.flag_examples.setdefault(name, [])
            selected = (
                events[mask]
                if examples is None
                else events[mask][: max(0, examples - len(dest))]
            )
            dest.extend(selected.tolist())

    def batch(self, data):
        c = self.counts
        ids = ak.to_numpy(data["event_number"])
        if len(set(ids.tolist())) != len(ids) or self.event_ids.intersection(
            ids.tolist()
        ):
            raise ValueError("duplicate event number in the same source file")
        self.event_ids.update(ids.tolist())
        if not (
            np.all(ak.to_numpy(data["momentum_unit"]) == 1)
            and np.all(ak.to_numpy(data["length_unit"]) == 0)
        ):
            raise ValueError("expected HepMC3 GEV and MM")
        n = len(ids)
        c["events"] += n
        self.flag("events_with_weights", ak.to_numpy(ak.num(data["weights"])) > 0, ids)
        npar = ak.to_numpy(ak.num(data["pid"]))
        nv = ak.to_numpy(ak.num(data["v1"]))
        pe = np.repeat(np.arange(n), npar)
        pdg, status = _flat(data["pid"]), _flat(data["status"])
        prod, end = _roles(data["links1"], data["links2"], npar, nv)
        mom = np.stack([_flat(data["p" + str(i)]) for i in range(1, 5)], axis=1)
        v = np.stack([_flat(data["v" + str(i)]) for i in range(1, 5)], axis=1)
        if not np.all(np.isfinite(mom)) or not np.all(np.isfinite(v)):
            raise ValueError("nonfinite four-vector or vertex")
        event_pos = np.stack(
            [ak.to_numpy(data["e" + str(i)]) for i in range(1, 5)], axis=1
        )
        if not np.all(np.isfinite(event_pos)):
            raise ValueError("nonfinite collision position")
        self.flag(
            "events_with_nonzero_event_position", np.any(event_pos != 0, axis=1), ids
        )
        c["vertices"] += len(v)
        c["vertices_with_any_explicit_nonzero_coordinate"] += int(
            np.any(v != 0, axis=1).sum()
        )

        def event_count(mask):
            return np.bincount(pe[mask], minlength=n)

        tau = (np.abs(pdg) == 15) & (status == 2)
        em, pp = (pdg == 11) & (status == 4), (pdg == 2212) & (status == 4)
        tm, tp = tau & (pdg == 15), tau & (pdg == -15)
        good_tau = (event_count(tm) == 1) & (event_count(tp) == 1)
        self.flag("nonunique_tau_pair", ~good_tau, ids)
        self.flag(
            "nonunique_ep_beam", (event_count(em) != 1) | (event_count(pp) != 1), ids
        )
        self.flag("events_with_553", event_count(pdg == 553) > 0, ids)
        self.flag(
            "events_with_attributes", ak.to_numpy(ak.num(data["attribute_id"])) > 0, ids
        )
        c["taus"] += int(tau.sum())
        linked = tau & (prod >= 0) & (end >= 0)
        self.flag("taus_missing_decay_or_production_vertex", tau & ~linked, ids[pe])
        diff = v[end[linked]] - v[prod[linked]]
        self.flag(
            "taus_with_different_stored_vertex_four_positions",
            np.any(diff != 0, axis=1),
            ids[pe[linked]],
        )
        if np.any(linked):
            self.extrema(
                "stored_parent_end_minus_production_distance_mm",
                np.linalg.norm(diff[:, :3], axis=1),
            )
        # The source particle graph is raw HepMC. Build sums/counts once per
        # production vertex, before any detector propagation or decay-in-flight.
        children = prod >= 0
        nvertices = len(v)

        def at_vertex(mask):
            return np.bincount(prod[children & mask], minlength=nvertices)

        sums = np.stack(
            [
                np.bincount(prod[children], weights=q[children], minlength=nvertices)
                for q in mom.T
            ],
            axis=1,
        )
        for label, mask in (("tau", linked), ("K0S", (pdg == 310) & (end >= 0))):
            vres = np.max(np.abs(mom[mask] - sums[end[mask]]), axis=1)
            c[label + "_decays_checked"] += len(vres)
            self.extrema(label + "_direct_decay_maxabs_GeV", vres)
            self.flag(label + "_direct_decay_above_1MeV", vres > 0.001, ids[pe[mask]])
        modes = []
        # Require the flavour-specific charged lepton and its matching
        # anti-neutrino, or a hadron, at the actual signed tau decay vertex.
        had = at_vertex((np.abs(pdg) >= 100) & (np.abs(pdg) < 1_000_000_000))
        for sign, label in ((1, "tau_minus"), (-1, "tau_plus")):
            prompt = at_vertex(pdg == sign * 16) > 0
            electron = (at_vertex(pdg == sign * 11) > 0) & (
                at_vertex(pdg == -sign * 12) > 0
            )
            muon = (at_vertex(pdg == sign * 13) > 0) & (
                at_vertex(pdg == -sign * 14) > 0
            )
            had_only = (
                (had > 0)
                & (at_vertex(pdg == -sign * 12) == 0)
                & (at_vertex(pdg == -sign * 14) == 0)
            )
            vmode = np.select(
                [
                    prompt & electron & ~muon & (had == 0),
                    prompt & muon & ~electron & (had == 0),
                    prompt & had_only,
                ],
                [0, 1, 2],
                default=3,
            )
            leg = linked & (pdg == sign * 15) & good_tau[pe]
            mode = np.full(n, 3, dtype=int)
            mode[pe[leg]] = vmode[end[leg]]
            modes.append(mode)
            for i, mode_name in enumerate(("e", "mu", "h", "unclassified")):
                c[label + "_" + mode_name] += int(np.sum(mode == i))
        low, high = np.minimum(*modes), np.maximum(*modes)
        for i, label in enumerate(("e", "mu", "h")):
            for j, other in enumerate(("e", "mu", "h")):
                if i <= j:
                    c["channel_" + label + other] += int(
                        np.sum((low == i) & (high == j))
                    )
        c["channel_unclassified"] += int(np.sum(high == 3))
        for particle, label in ((em, "electron"), (pp, "proton")):
            self.extrema(label + "_beam_energy_GeV", mom[particle, 3])

        def four_sum(mask):
            return np.stack(
                [np.bincount(pe[mask], weights=q[mask], minlength=n) for q in mom.T],
                axis=1,
            )

        def m2(x):
            return x[:, 3] ** 2 - (x[:, :3] ** 2).sum(axis=1)

        def timelike_mass(x):
            squared = m2(x)
            if np.any(squared <= 0):
                raise ValueError("expected a timelike pair or hadronic four-vector")
            return np.sqrt(squared)

        pair = four_sum(tau)
        self.extrema("tau_pair_mass_GeV", timelike_mass(pair[good_tau]))
        # Include every stable truth particle. Only unique ep beams enter the comparison.
        unique = (event_count(em) == 1) & (event_count(pp) == 1)
        resid = four_sum(em | pp) - four_sum(status == 1)
        absolute = np.max(np.abs(resid), axis=1)
        self.extrema("ep_minus_all_stable_maxabs_GeV", absolute[unique])
        self.flag(
            "ep_closure_above_1MeV", unique & (absolute > 0.001), ids, examples=None
        )
        # Find only the outgoing electron produced at the incoming electron vertex.
        # tau electrons are not beam-electron candidates, including in ee and eμ.
        electron_end = np.full(n, -1, dtype=int)
        electron_end[pe[em]] = end[em]
        ep = (pdg == 11) & (status == 1) & (prod >= 0) & (prod == electron_end[pe])
        kine_ok = unique & (event_count(ep) == 1)
        self.flag("unresolved_scattering_kinematics", ~kine_ok, ids)
        q = four_sum(em) - four_sum(ep)
        q2 = -m2(q)
        self.extrema("Q2_GeV2", q2[kine_ok])
        self.extrema("W_GeV", timelike_mass((q + four_sum(pp))[kine_ok]))
        self.flag("Q2_above_0p01_GeV2", kine_ok & (q2 > 0.01), ids)
        self.flag("Q2_above_1_GeV2", kine_ok & (q2 > 1.0), ids)


def file_result(path):
    path = Path(path)
    digest = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(2**20), b""):
            digest.update(block)
    a = Census()
    with uproot.open(path) as h:
        t = h["hepmc3_tree"]
        if t.num_entries == 0:
            raise ValueError("empty HepMC3 tree")
        branches = {
            k: "hepmc3_event/" + k
            for k in (
                "event_number",
                "links1",
                "links2",
                "momentum_unit",
                "length_unit",
                "weights",
                "attribute_id",
            )
        }
        branches.update(
            {k: "hepmc3_event/particles/particles." + k for k in ("pid", "status")}
        )
        for i in range(1, 5):
            branches["p" + str(i)] = (
                "hepmc3_event/particles/particles.momentum.m_v" + str(i)
            )
            branches["v" + str(i)] = (
                "hepmc3_event/vertices/vertices.position.m_v" + str(i)
            )
            branches["e" + str(i)] = "hepmc3_event/event_pos/event_pos.m_v" + str(i)
        for start in range(0, t.num_entries, 5000):
            stop = min(t.num_entries, start + 5000)
            a.batch(
                {
                    k: t[b].array(entry_start=start, entry_stop=stop)
                    for k, b in branches.items()
                }
            )

        def meta(k):
            return t["GenRunInfo/" + k].array(entry_stop=1)[0].to_list()

        attrs = dict(zip(meta("attribute_name"), meta("attribute_string"), strict=True))
        meta_weight_names, meta_tools = meta("weight_names"), meta("tool_name")
        metadata = {
            k: v
            for k, v in attrs.items()
            if k.startswith("ab_")
            or k
            in (
                "ion_beam_energy",
                "ion_beam_pdg",
                "electron_beam_energy",
                "electron_beam_pdg",
                "afterburner_config_name",
            )
        }
    return {
        "file": path.name,
        "size_bytes": path.stat().st_size,
        "sha256": digest.hexdigest(),
        "events": len(a.event_ids),
        "event_number_range": [min(a.event_ids), max(a.event_ids)],
        "counts": dict(sorted(a.counts.items())),
        "ranges": a.ranges,
        "first_flagged_event_numbers": a.flag_examples,
        "first_event_run_attributes": metadata,
        "first_event_run_attribute_keys": list(attrs),
        "first_event_weight_names": meta_weight_names,
        "first_event_generator_tool_names": meta_tools,
    }


def combine(rows):
    rows = sorted(rows, key=lambda r: r["file"])
    sample, published = identify([r["file"] for r in rows])
    size, archive_hash = ARCHIVES[sample]
    counts = Counter()
    ranges = {}
    for r in rows:
        counts.update(r["counts"])
        for k, (a, b) in r["ranges"].items():
            lo, hi = ranges.get(k, [a, b])
            ranges[k] = [min(lo, a), max(hi, b)]
    return {
        "format": 2,
        "description": "Original HepMC3 ROOT, afterburner output before detector simulation",
        "sample": sample,
        "catalogue": SOURCE,
        "published_runs": len(published),
        "sources_scanned": len(rows),
        "all_published_runs": len(rows) == len(published),
        "reference_archive": {
            "name": sample + ".tar.gz",
            "bytes": size,
            "sha256": archive_hash,
            "matching_hepmc3_root_members": 50,
            "archived_run_numbers": [0, 49],
        },
        "units": {"energy": "GeV", "position": "mm", "ct": "mm"},
        "counts": dict(sorted(counts.items())),
        "ranges": ranges,
        "run_metadata": {
            "sources_with_run_weight_names": sum(
                bool(r.get("first_event_weight_names")) for r in rows
            ),
            "sources_with_generator_tool_names": sum(
                bool(r.get("first_event_generator_tool_names")) for r in rows
            ),
            "sources_reporting_18_GeV_and_PDG_11_for_both_beams": sum(
                all(
                    r.get("first_event_run_attributes", {}).get(f"{beam}_beam_energy")
                    == "18"
                    and r.get("first_event_run_attributes", {}).get(f"{beam}_beam_pdg")
                    == "11"
                    for beam in ("electron", "ion")
                )
                for r in rows
            ),
            "sources_reporting_enabled_afterburner": sum(
                r.get("first_event_run_attributes", {}).get("ab_afterburner_is_used")
                == "1"
                for r in rows
            ),
        },
    }


def scan_inputs(paths, jobs=1):
    paths = list(paths)
    if jobs < 1:
        raise ValueError("expected positive jobs")
    identify([Path(p).name for p in paths])
    if jobs == 1:
        return [file_result(p) for p in paths]
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        return list(pool.map(file_result, paths))


def census(paths, jobs=1):
    return combine(scan_inputs(paths, jobs))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("sources", nargs="+", type=Path)
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument(
        "--local-diagnostics",
        type=Path,
        help="optional separate local file with per-source checksums and event addresses",
    )
    args = ap.parse_args()
    if (
        args.local_diagnostics
        and args.local_diagnostics.resolve() == args.output.resolve()
    ):
        ap.error("aggregate output and local diagnostics must use different paths")
    rows = scan_inputs(args.sources, args.jobs)
    data = combine(rows)
    if args.local_diagnostics:
        args.local_diagnostics.parent.mkdir(parents=True, exist_ok=True)
        with args.local_diagnostics.open("x") as f:
            json.dump(rows, f, indent=2, sort_keys=True, allow_nan=False)
            f.write("\n")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x") as f:
        json.dump(data, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
