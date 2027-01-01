"""Search the checked production files for repeated generator phase-space points.

Compare event-level, frame-invariant coordinates and a generator-graph species
signature. Matching does not prove identical random seeds; distinct points also
do not certify generator independence. Output only aggregate counts and maxima by optics.
"""

import argparse
from bisect import bisect_right
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from math import fsum, hypot, isfinite
from pathlib import Path
import re

from .gen_reader import iter_gen_events
from .samples import inventory

# Absolute numerical tolerances, not detector resolutions. Q^2 is in GeV^2.
TOL = 1.0e-7
COORDS = (
    "W2_GeV2",
    "q2_GeV2",
    "t_GeV2",
    "s_GeV2",
    "mass_tautau_GeV",
    "k_dot_tauminus_GeV2",
    "k_dot_visminus_GeV2",
    "k_dot_visplus_GeV2",
    "visible_pair_mass2_GeV2",
)


def dot(a, b):
    return a[3] * b[3] - fsum(x * y for x, y in zip(a[:3], b[:3]))


def signature(particles, lab):
    """Return topology and coordinates. Select roles by status, PDG, and edges."""
    s = tuple(lab[k] for k in COORDS[:5])
    if any(x is None for x in s):
        return None

    def one(code, status):
        roles = [
            i
            for i, p in enumerate(particles)
            if p["pdg"] == code and p["status"] == status
        ]
        return roles[0] if len(roles) == 1 else None

    def p4(i):
        p = particles[i]
        xyz = (p["px"], p["py"], p["pz"])
        return (*xyz, hypot(*xyz, p["mass"]))

    e, tm, tp = one(11, 4), one(15, 2), one(-15, 2)
    if None in (e, tm, tp):
        return None

    def visible(i):
        active = list(particles[i]["daughters"])
        seen = set()
        visible = []
        while active:
            j = active.pop()
            if j in seen:
                continue
            seen.add(j)
            p = particles[j]
            if p["status"] == 1:
                if abs(p["pdg"]) not in (12, 14, 16):
                    visible.append(p4(j))
            else:
                active.extend(p["daughters"])
        return tuple(map(fsum, zip(*visible))) if visible else (0.0, 0.0, 0.0, 0.0)

    a, b = visible(tm), visible(tp)
    vs = tuple(x + y for x, y in zip(a, b))
    k = p4(e)
    coords = s + (dot(k, p4(tm)), dot(k, a), dot(k, b), dot(vs, vs))
    if not all(map(isfinite, coords)):
        return None
    graph = sorted(
        (
            p["status"],
            p["pdg"],
            tuple(sorted(particles[j]["pdg"] for j in p["parents"])),
        )
        for p in particles
    )
    return hashlib.sha256(str(graph).encode("ascii")).hexdigest(), coords


_RECO_NAME = re.compile(r"_(\d+)\.(\d+)\.eicrecon\.edm4eic(?:\.rnt)?\.root$")


def _parse_reco_name(name):
    match = _RECO_NAME.search(Path(name).name)
    if not match:
        return None
    return tuple(map(int, match.groups()))


def inspect_file(job):
    sample, rel, expected_size, cache = job
    path = Path(cache) / Path(rel).name
    parsed = _parse_reco_name(path.name)
    if parsed is None or path.stat().st_size != expected_size:
        raise ValueError(f"Unexpected file name or size for {rel}")
    run, chunk = parsed
    frames, frame_n, header_weights = {}, Counter(), Counter()
    points = []
    n = 0
    weight_vectors = 0
    n_removed = 0
    for ev in iter_gen_events(path):
        n += 1
        fc = ev["frame_check"]
        h = ev["header"]
        n_removed += ev["counts"]["total"] - ev["counts"]["kept"]
        if h is not None:
            header_weights[str(h["weight"])] += 1
            weight_vectors += bool(h["weights"])
        if fc["headon"] is not None:
            frame_n["both_frames"] += 1
            frame_n["same_particle_content"] += bool(fc["same_particle_content"])
            for k, v in fc["delta"].items():
                if v is not None:
                    frames[k] = max(frames.get(k, 0.0), abs(v))
                    frame_n[k] += 1
        point = signature(ev["particles"], fc["lab"])
        if point is not None:
            graph, coords = point
            points.append((sample, run, chunk, ev["entry"], graph, coords))
    meta = dict(
        sample=sample,
        events=n,
        usable_signatures=len(points),
        frame_counts=dict(frame_n),
        max_abs_frame_delta=frames,
        header_weights=dict(header_weights),
        nonempty_header_weight_vectors=weight_vectors,
        simulator_rows_removed=n_removed,
    )
    return meta, points


def match_summary(points, *, hard_only=False):
    """Search neighboring W² coordinates; avoids rounding-boundary false negatives."""
    groups = defaultdict(list)
    present = set()
    axes = COORDS[:6] if hard_only else COORDS
    for sample, run, chunk, entry, graph, coords in points:
        groups[None if hard_only else graph].append(
            (coords[: len(axes)], (sample, run, chunk, entry))
        )
        present.add(sample)
    overlaps = Counter()
    aligned = Counter()
    for group in groups.values():
        group.sort()
        keys = [coords[0] for coords, _ in group]
        for j, (coords, i) in enumerate(group):
            for d, k in group[j + 1 : bisect_right(keys, coords[0] + TOL)]:
                diffs = [abs(a - b) for a, b in zip(coords, d, strict=True)]
                if max(diffs) > TOL:
                    continue
                which = " / ".join(sorted((i[0], k[0])))
                overlaps[which] += 1
                aligned[which] += i[1:] == k[1:]
    out = []
    for i, a in enumerate(sorted(present)):
        for b in sorted(present)[i:]:
            key = " / ".join([a, b])
            out.append(
                dict(
                    samples=[a, b],
                    matching_pairs=overlaps[key],
                    aligned_pairs=aligned[key],
                )
            )
    return out


def paired_decay_checks(points):
    """Compare *all* aligned hi-acceptance/hi-divergence rows, including failures."""
    tables = {
        name: {}
        for name in (
            "exclusive-Upsilon1S-hiacc-Ditau",
            "exclusive-Upsilon1S-hidiv-Ditau",
        )
    }
    for sample, run, chunk, entry, graph, coords in points:
        if sample in tables:
            tables[sample][run, chunk, entry] = graph, coords
    a, b = tables.values()
    common = sorted(a.keys() & b.keys())
    n_graph = n_hard = n_full = 0
    for key in common:
        ga, ca = a[key]
        gb, cb = b[key]
        diff = [abs(x - y) for x, y in zip(ca, cb)]
        n_graph += ga == gb
        n_hard += max(diff[:6]) <= TOL
        if ga == gb and max(diff) <= TOL:
            n_full += 1
    return dict(
        aligned_checked=len(common),
        only_hiacc=len(a) - len(common),
        only_hidiv=len(b) - len(common),
        hard_kinematics_agree=n_hard,
        graph_species_agree=n_graph,
        full_signatures_agree=n_full,
    )


OPTICS = {
    "exclusive-Upsilon1S-Ditau": "9x130",
    "exclusive-Upsilon1S-hiacc-Ditau": "9x275_high_acceptance",
    "exclusive-Upsilon1S-hidiv-Ditau": "9x275_high_divergence",
}


def public_summary(meta, hard, full, paired):
    """Allowlist numerical aggregates. No individual input or event mapping is serialized."""
    optics = {}
    for campaign, label in OPTICS.items():
        files = [m for m in meta if m["sample"] == campaign]
        optics[label] = {
            "events": sum(m["events"] for m in files),
            "usable_signatures": sum(m["usable_signatures"] for m in files),
            "events_with_both_frames": sum(
                m["frame_counts"].get("both_frames", 0) for m in files
            ),
            "matching_particle_content": sum(
                m["frame_counts"].get("same_particle_content", 0) for m in files
            ),
            "simulator_particles_removed": sum(
                m["simulator_rows_removed"] for m in files
            ),
            "maximum_frame_differences": {
                k: max(
                    (m["max_abs_frame_delta"].get(k, 0.0) for m in files), default=0.0
                )
                for k in COORDS[:5]
            },
        }
    comparisons = {}
    for label, checks in (("hard_matches", hard), ("matches_including_decay", full)):
        for c in checks:
            a, b = c["samples"]
            comparisons.setdefault(OPTICS[a] + " / " + OPTICS[b], {})[label] = c[
                "matching_pairs"
            ]
    alignment = {
        key: paired[key]
        for key in (
            "aligned_checked",
            "hard_kinematics_agree",
            "graph_species_agree",
            "full_signatures_agree",
            "only_hiacc",
            "only_hidiv",
        )
    }
    return dict(
        optics=optics, comparison_counts=comparisons, paired_optics_counts=alignment
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--cache", type=Path, required=True, help="directory of catalogue basenames"
    )
    p.add_argument(
        "--chunks",
        type=int,
        nargs="+",
        default=[0, 50],
        help="selected chunk numbers in every run",
    )
    p.add_argument("--jobs", type=int, default=2)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    if (
        a.jobs < 1
        or not a.chunks
        or len(set(a.chunks)) != len(a.chunks)
        or any(c < 0 for c in a.chunks)
    ):
        p.error("Expected positive jobs and distinct non-negative chunks")
    jobs = []
    chunks = set(a.chunks)
    for sample, rows in inventory().items():
        found = defaultdict(set)
        for rel, size, run in rows:
            parsed = _parse_reco_name(rel)
            if parsed is None:
                raise ValueError(f"Unexpected file name for {rel}")
            _, chunk = parsed
            if chunk in chunks:
                jobs.append((sample, rel, size, a.cache))
                found[run].add(chunk)
        if len(found) != 10 or any(cs != chunks for cs in found.values()):
            p.error(f"Incomplete set of requested chunks for {sample}")
    with ProcessPoolExecutor(max_workers=a.jobs) as pool:
        points = []
        meta = []
        for m, rows in pool.map(inspect_file, jobs):
            meta.append(m)
            points.extend(rows)
    result = public_summary(
        meta,
        match_summary(points, hard_only=True),
        match_summary(points),
        paired_decay_checks(points),
    )
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
