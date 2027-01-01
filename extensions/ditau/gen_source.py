"""Inspect original, afterburned HepMC3 ROOT inputs and compare them with EDM truth.

Pair local files by the npsim input basename, skip offset and event numbers.
HepMC3 inputs must use GeV and mm.
"""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import math
import re
import shlex
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

AXES = ("x", "y", "z")
P4 = [f"particles.momentum.m_v{i}" for i in range(1, 5)]
V4 = [f"vertices.position.m_v{i}" for i in range(1, 5)]
X4 = [f"event_pos.m_v{i}" for i in range(1, 5)]
C_MM_NS = 299.792458


def sha256(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def scalar(a):
    return np.asarray(ak.to_numpy(a))


def sample_pid(pdg, status, code, state):
    mask = (pdg == code) & (status == state)
    if not ak.all(ak.sum(mask, axis=1) == 1):
        raise ValueError(
            f"expected exactly one status {state} particle with signed PDG {code}"
        )
    return ak.firsts((ak.local_index(pdg) + 1)[mask], axis=1)


def graph(npart, nvert, links1, links2):
    """HepMC3 signed 1-based IDs: particle -> vertex or vertex -> particle."""
    begin, end = {}, {}
    incoming = defaultdict(list)
    for a, b in zip(links1, links2, strict=True):
        if 1 <= a <= npart and -nvert <= b < 0:
            if a in end:
                raise ValueError("multiple end vertices for one HepMC particle")
            end[a] = b
            incoming[b].append(a)
        elif -nvert <= a < 0 and 1 <= b <= npart:
            if b in begin:
                raise ValueError("multiple production vertices for one HepMC particle")
            begin[b] = a
        else:
            raise ValueError("invalid signed HepMC3 graph link")
    return begin, end, incoming


def position(vertex, vertices, event_pos, incoming, begin):
    # Match GenVertex::position inheritance for these acyclic generator graphs.
    seen = set()
    while vertex is not None:
        if vertex in seen:
            raise ValueError("cycle in HepMC3 vertex inheritance")
        seen.add(vertex)
        point = vertices[-vertex - 1]
        if any(x != 0 for x in point):
            return point
        vertex = next((begin[i] for i in incoming[vertex] if i in begin), None)
    return event_pos


def compare(path, reco_path):
    """Pair an entire reconstructed file with the exact block specified by npsim."""
    from .reader import _id_map

    with (
        uproot.open(path, array_cache=None) as f,
        uproot.open(reco_path, array_cache=None) as rec,
    ):
        t, e = f["hepmc3_tree"], rec["events"]
        run = rec["runs"]
        params = dict(
            zip(
                run["GPStringKeys"].array()[0].to_list(),
                run["GPStringValues"].array()[0].to_list(),
                strict=True,
            )
        )
        cmd = shlex.split(params["CommandLine"][0])
        if Path(cmd[cmd.index("--inputFiles") + 1]).name != Path(path).name:
            raise ValueError("GEN file does not match the npsim input basename")
        offset = int(cmd[cmd.index("--skipNEvents") + 1])
        if offset < 0 or offset + e.num_entries > t.num_entries:
            raise ValueError("the source block is outside the generator file")
        if (
            e.num_entries <= 0
            or int(cmd[cmd.index("--numberOfEvents") + 1]) != e.num_entries
        ):
            raise ValueError("incomplete npsim event block")
        read = lambda k: (
            t[k].array(entry_start=offset, entry_stop=offset + e.num_entries).to_list()
        )
        if set(read("momentum_unit")) != {1} or set(read("length_unit")) != {0}:
            raise ValueError("expected HepMC3 units GEV/MM")
        ids = read("event_number")
        evnums = e["EventHeader.eventNumber"].array()
        if (
            not ak.all(ak.num(evnums) == 1)
            or len(set(ids)) != len(ids)
            or ids != ak.firsts(evnums).to_list()
        ):
            raise ValueError("event number mismatch")
        pdg, sta = read("particles.pid"), read("particles.status")
        left, right = read("links1"), read("links2")
        gen_p4, gen_v4, epos = [
            list(zip(*(read(k) for k in group), strict=True)) for group in (P4, V4, X4)
        ]
        st = e["MCParticles.generatorStatus"].array()
        keep = st != 0
        edm = {
            k: e["MCParticles." + k].array()[keep].to_list()
            for k in (
                "PDG",
                "momentum",
                "mass",
                "vertex",
                "endpoint",
                "time",
                "parents_begin",
                "parents_end",
            )
        }
        srcidx = ak.local_index(st)[keep].to_list()
        st = st[keep].to_list()
        imc = next(k for k, v in _id_map(rec).items() if v == "MCParticles")
        end = ak.Array([max(a, default=0) for a in edm["parents_end"]])
        idx = e["_MCParticles_parents.index"].array()
        needed = ak.local_index(idx) < end
        ids_mc = e["_MCParticles_parents.collectionID"].array()[needed]
        if not ak.all(ids_mc == imc):
            raise ValueError("foreign EDM MC parent collection")
        idx = idx[needed].to_list()
        counts, maxima = Counter(), Counter()
        for j in range(e.num_entries):
            counts["events"] += 1
            if pdg[j] != edm["PDG"][j] or sta[j] != st[j]:
                counts["particle_order_or_identity_mismatch"] += 1
                continue
            n = len(pdg[j])
            points = list(zip(*gen_v4[j], strict=True))
            begin, ends, inc = graph(n, len(points), left[j], right[j])
            p4 = np.asarray(gen_p4[j]).T
            if not np.all(np.isfinite(p4)):
                raise ValueError("nonfinite input momentum")
            p3 = np.array([[v[k] for k in AXES] for v in edm["momentum"][j]])
            mass = np.asarray(edm["mass"][j])
            if not (np.all(np.isfinite(p3)) and np.all(np.isfinite(mass))):
                raise ValueError("nonfinite EDM particle kinematics")
            energy = np.sqrt(
                np.maximum(0.0, np.sum(p3 * p3, axis=1) + mass * abs(mass))
            )
            delta = np.max(np.abs(p3 - p4[:, :3]))
            maxima["momentum_component_GeV"] = max(
                maxima["momentum_component_GeV"], float(delta)
            )
            maxima["energy_GeV"] = max(
                maxima["energy_GeV"], float(np.max(abs(energy - p4[:, 3])))
            )
            if delta > 1e-7:
                counts["momentum_mismatch_over_1e-7_GeV"] += 1
            counts["generator_particles"] += n
            mapping = {i: k + 1 for k, i in enumerate(srcidx[j])}
            parents = []
            for first, last in zip(
                edm["parents_begin"][j], edm["parents_end"][j], strict=True
            ):
                if not (0 <= first <= last <= len(idx[j])):
                    raise ValueError("invalid EDM parent offsets")
                parents.append(sorted(mapping.get(i, -1) for i in idx[j][first:last]))
            if parents != [sorted(inc.get(begin.get(k), [])) for k in range(1, n + 1)]:
                counts["parent_graph_mismatch"] += 1
            if delta > 1e-5:
                counts["momentum_mismatch_over_1e-5_GeV"] += 1
            for i, p in enumerate(pdg[j]):
                if abs(p) != 15 or sta[j][i] != 2:
                    continue
                if i + 1 not in begin or i + 1 not in ends:
                    raise ValueError("missing tau vertex")
                start = position(begin[i + 1], points, epos[j], inc, begin)
                finish = position(ends[i + 1], points, epos[j], inc, begin)
                dv = math.dist(start[:3], finish[:3])
                ev = edm["vertex"][j][i]
                ee = edm["endpoint"][j][i]
                x = [ev[k] for k in AXES]
                y = [ee[k] for k in AXES]
                counts["tau_legs"] += 1
                counts["hepmc_flight_over_1nm"] += int(dv > 1e-6)
                counts["edm_flight_over_1nm"] += int(math.dist(x, y) > 1e-6)
                for key, val in (
                    ("hepmc_tau_flight_mm", dv),
                    ("edm_tau_flight_mm", math.dist(x, y)),
                    ("production_vertex_difference_mm", math.dist(start[:3], x)),
                    ("decay_vertex_difference_mm", math.dist(finish[:3], y)),
                    (
                        "production_time_difference_ns",
                        abs(start[3] / C_MM_NS - edm["time"][j][i]),
                    ),
                ):
                    maxima[key] = max(maxima[key], val)
    return {"counts": dict(counts), "max_abs": dict(maxima)}


def hard_scatter(t, start, stop, direct_ditau):
    """Extract beam, scattered electron and proton and the hard pair's four-vector."""
    read = lambda k: t[k].array(entry_start=start, entry_stop=stop)
    if not ak.all(read("momentum_unit") == 1):
        raise ValueError("expected HepMC3 momenta in GeV")
    pid, st = read("particles.pid"), read("particles.status")
    a, b = read("links1"), read("links2")
    ix = ak.local_index(pid) + 1

    def require_one(ids):
        if not ak.all(ak.num(ids) == 1):
            raise ValueError("ambiguous control topology")
        return ak.firsts(ids)

    def children(p):
        vertex = require_one(b[(a == p) & (b < 0)])
        return b[(a == vertex) & (b > 0)]

    beam = sample_pid(pid, st, 11, 4)
    proton = sample_pid(pid, st, 2212, 4)
    ec = children(beam)
    hard = children(proton)

    def check_indices(group):
        if not ak.all(ak.all((group >= 1) & (group <= ak.num(pid)), axis=1)):
            raise ValueError("invalid control daughter index")

    def pick(children, pdg, status):
        check_indices(children)
        return require_one(
            children[(pid[children - 1] == pdg) & (st[children - 1] == status)]
        )

    scattered = pick(ec, 11, 1)
    recoil = pick(hard, 2212, 1)
    species, state = (15, 2) if direct_ditau else (11, 1)
    upsilon = hard[(pid[hard - 1] == 553) & (st[hard - 1] == 2)]
    if ak.any(ak.num(upsilon) > 1):
        raise ValueError("ambiguous control topology")
    has_upsilon = ak.num(upsilon) == 1
    if ak.any(has_upsilon):
        direct_pair = (abs(pid[hard - 1]) == species) & (st[hard - 1] == state)
        if ak.any(has_upsilon & ak.any(direct_pair, axis=1)):
            raise ValueError("ambiguous control topology")
        ups_id = ak.fill_none(ak.firsts(upsilon), 0)
        ups_vertex = b[(a == ups_id) & (b < 0)]
        if not ak.all(ak.where(has_upsilon, ak.num(ups_vertex) == 1, True)):
            raise ValueError("ambiguous control topology")
        vid = ak.fill_none(ak.firsts(ups_vertex), 0)
        decay = ak.where(has_upsilon, b[(a == vid) & (b > 0)], hard)
    else:
        decay = hard
    pair = [pick(decay, flavour, state) for flavour in (species, -species)]
    fields = [read(k) for k in P4]

    def vec(index):
        return np.stack([scalar(ak.firsts(v[ix == index])) for v in fields])

    output = {
        lab: vec(index)
        for lab, index in zip(
            ("incoming_e", "incoming_p", "scattered_e", "recoil_p"),
            (beam, proton, scattered, recoil),
            strict=True,
        )
    }
    output["negative_leg"] = vec(pair[0])
    output["pair"] = output["negative_leg"] + vec(pair[1])
    return scalar(read("event_number")), output


def decay_cos(vectors):
    """Cosine between the virtual photon and negative leg in the pair rest frame."""
    pair = vectors["pair"]
    q = vectors["incoming_e"] - vectors["scattered_e"]
    lepton = vectors["negative_leg"]

    def dot(a, b):
        return a[3] * b[3] - np.sum(a[:3] * b[:3], axis=0)

    m2 = dot(pair, pair)
    if np.any(m2 <= 0):
        raise ValueError("invalid pair rest frame")
    e1, eq = dot(lepton, pair) / np.sqrt(m2), dot(q, pair) / np.sqrt(m2)
    den = (e1**2 - dot(lepton, lepton)) * (eq**2 - dot(q, q))
    if np.any(den <= 0):
        raise ValueError("undefined helicity axis or decay direction")
    cos = (e1 * eq - dot(lepton, q)) / np.sqrt(den)
    if not np.all(np.isfinite(cos)) or np.any(np.abs(cos) > 1 + 1e-7):
        raise ValueError("unphysical decay angle")
    return np.clip(cos, -1, 1)


def compare_ee(src, control, step=10000):
    """Independent ee final-state control, kept separate from GEN→EDM closure."""
    maxima = Counter()
    counts = Counter()
    angles = {"tau": [], "e": []}
    with (
        uproot.open(src, array_cache=None) as f,
        uproot.open(control, array_cache=None) as fc,
    ):
        t, g = f["hepmc3_tree"], fc["hepmc3_tree"]
        if t.num_entries != g.num_entries:
            raise ValueError("different control file lengths")
        for start in range(0, t.num_entries, step):
            stop = min(t.num_entries, start + step)
            i, x = hard_scatter(t, start, stop, True)
            j, y = hard_scatter(g, start, stop, False)
            if not np.array_equal(i, j):
                raise ValueError("ee control event-number mismatch")
            for mode, vectors in (("tau", x), ("e", y)):
                angles[mode].append(decay_cos(vectors))
            for key in ("incoming_e", "incoming_p", "scattered_e", "recoil_p", "pair"):
                delta = np.max(np.abs(x[key] - y[key]), axis=0)
                counts[key + "_within_1e-6_GeV"] += int(np.sum(delta <= 1e-6))
                maxima[key] = max(maxima[key], float(np.max(delta)))
            counts["events"] += stop - start
    if not counts["events"]:
        raise ValueError("empty control file")
    tau, electron = (np.concatenate(angles[k]) for k in ("tau", "e"))
    edge = np.linspace(-1, 1, 21)
    stats = {"cos_bin_edges": edge.tolist()}
    for k, c in (("tau", tau), ("e", electron)):
        stats[k] = {
            "mean_cos2": float(np.mean(c * c)),
            "sem_cos2": float(np.std(c * c, ddof=1) / np.sqrt(len(c))),
            "counts": np.histogram(c, bins=edge)[0].tolist(),
        }
    diff = tau * tau - electron * electron
    stats["paired_difference_mean_cos2"] = float(np.mean(diff))
    stats["paired_difference_sem"] = float(np.std(diff, ddof=1) / np.sqrt(len(diff)))
    return {
        "decay_angle": stats,
        "sample": setting(src),
        "counts": dict(counts),
        "max_abs_p4_component_difference_GeV": dict(maxima),
    }


def setting(source):
    names = {
        "9To130_ip6_ep_130x10": "exclusive-Upsilon1S-Ditau",
        "9To275_ip6_hiacc_275x10": "exclusive-Upsilon1S-hiacc-Ditau",
        "9To275_ip6_hidiv_275x10": "exclusive-Upsilon1S-hidiv-Ditau",
    }
    m = re.fullmatch(
        r"eic_slight_Upsilon1S_(.+)_\d+\.hepmc3\.tree\.root", Path(source).name
    )
    if m is None or m[1] not in names:
        raise ValueError("unrecognized ditau source optics")
    return names[m[1]]


def job(arg):
    src, recos = arg
    return {"sample": setting(src), "blocks": [compare(src, r) for r in recos]}


def aggregate(blocks, max_key):
    counts, maxima = Counter(), {}
    for b in blocks:
        counts.update(b["counts"])
        for key, value in b[max_key].items():
            maxima[key] = max(value, maxima.get(key, value))
    return {
        "counts": dict(sorted(counts.items())),
        max_key: dict(sorted(maxima.items())),
    }


def angular_summary(controls):
    """Combine histograms, sample means and paired standard errors by optics."""
    n = [c["counts"]["events"] for c in controls]
    records = [c["decay_angle"] for c in controls]
    edges = records[0]["cos_bin_edges"]
    if any(r["cos_bin_edges"] != edges for r in records):
        raise ValueError("incompatible decay angle bins")
    if len(records) == 1:
        return records[0]

    def pool(means, errors):
        total = sum(n)
        mean = math.fsum(v * k for v, k in zip(means, n, strict=True)) / total
        m2 = math.fsum(
            (k - 1) * k * se**2 + k * (v - mean) ** 2
            for k, v, se in zip(n, means, errors, strict=True)
        )
        return mean, math.sqrt(m2 / (total - 1) / total)

    out = {"cos_bin_edges": edges}
    for key in ("tau", "e"):
        mean, sem = pool(
            [r[key]["mean_cos2"] for r in records],
            [r[key]["sem_cos2"] for r in records],
        )
        counts = np.sum([r[key]["counts"] for r in records], axis=0).tolist()
        out[key] = {"mean_cos2": mean, "sem_cos2": sem, "counts": counts}
    out["paired_difference_mean_cos2"], out["paired_difference_sem"] = pool(
        [r["paired_difference_mean_cos2"] for r in records],
        [r["paired_difference_sem"] for r in records],
    )
    return out


def public_summary(files, controls):
    """Store only optics-level counts, extrema and angular histograms/moments."""
    samples = {}
    for setting_name in sorted({f["sample"] for f in files}):
        selected = [f for f in files if f["sample"] == setting_name]
        blocks = [b for f in selected for b in f["blocks"]]
        matched = aggregate(blocks, "max_abs")
        matched["counts"].update(source_files=len(selected), edm_blocks=len(blocks))
        for key in (
            "parent_graph_mismatch",
            "particle_order_or_identity_mismatch",
            "momentum_mismatch_over_1e-5_GeV",
        ):
            matched["counts"].setdefault(key, 0)
        sample = {"source_to_edm": matched}
        ee = [c for c in controls if c["sample"] == setting_name]
        if ee:
            control = aggregate(ee, "max_abs_p4_component_difference_GeV")
            control["decay_angle"] = angular_summary(ee)
            sample["ee_control"] = control
        samples[setting_name] = sample
    if any(c["sample"] not in samples for c in controls):
        raise ValueError("control optics missing from matched data")
    return {"schema": 2, "samples": samples}


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--gen",
        nargs="+",
        required=True,
        type=Path,
        help="original *.hepmc3.tree.root files",
    )
    p.add_argument(
        "--edm",
        nargs="+",
        required=True,
        type=Path,
        help="EDM blocks to pair by exact run basename",
    )
    p.add_argument(
        "--ee-control",
        nargs=2,
        action="append",
        default=[],
        type=Path,
        metavar=("TAUTAU", "EE"),
        help="optional independent pair of full, afterburned HepMC3 files",
    )
    p.add_argument(
        "--aggregate-public",
        action="store_true",
        default=True,
        help="write only counts, extrema and angle summaries by optics (default)",
    )
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--jobs", type=int, default=1)
    args = p.parse_args(argv)
    if args.jobs < 1:
        p.error("jobs must be positive")
    sources = {s.name.removesuffix(".hepmc3.tree.root"): s for s in args.gen}
    if len(sources) != len(args.gen) or len(set(x.name for x in args.edm)) != len(
        args.edm
    ):
        p.error("duplicate input")
    pairs = defaultdict(list)
    for r in sorted(args.edm):
        key = r.name.split(".", 1)[0]
        if key not in sources:
            p.error(f"no HepMC source for {r.name}")
        pairs[key].append(r)
    if set(pairs) != set(sources):
        p.error("every GEN source must have at least one EDM block")
    if len({src for src, _ in args.ee_control}) != len(args.ee_control):
        p.error("duplicate tau source in ee control")
    for src, _ in args.ee_control:
        if src not in sources.values():
            p.error("control tau source must also be supplied to --gen")
    tasks = [(sources[k], pairs[k]) for k in sorted(sources)]
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        results = list(pool.map(job, tasks))
    summary = public_summary(results, [compare_ee(x, y) for x, y in args.ee_control])
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    if any(
        b["counts"].get("parent_graph_mismatch", 0)
        or b["counts"].get("particle_order_or_identity_mismatch", 0)
        for f in results
        for b in f["blocks"]
    ):
        p.exit(
            1, "Particle identities or parent links differed; see the saved report.\n"
        )


if __name__ == "__main__":
    main()
