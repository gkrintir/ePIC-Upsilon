"""Audit generator flight distances and stored secondary-vertex inputs for a selected sample."""
import argparse
from collections import Counter
import json
import math
from pathlib import Path

import uproot

from . import reader, truth
from .run import source, validate_selection


VERTICES = ("SecondaryVerticesAMVF", "SecondaryVerticesHelix")
DISPLACEMENT_MM = 1e-8  # nonzero-record check, not a detector resolution


def check_vertex(b, e, ids, indices, pf_id, charges):
    """A stored vertex must link to distinct, existing, charged PF particles."""
    if not 0 <= b <= e <= len(indices) or len(indices) != len(ids):
        raise ValueError("invalid vertex association offsets")
    active = indices[b:e]
    return (len(active) == len(set(active)) and
            all(cid == pf_id and 0 <= j < len(charges) and math.isfinite(charges[j])
                and abs(charges[j]) == 1 for cid, j in zip(ids[b:e], active, strict=True)))


def audit(selection, cache=None, stage=False, step=500):
    validate_selection(selection)
    counts = Counter()
    vertices = {name: Counter() for name in VERTICES}
    files = []
    for row in selection["files"]:
        with source(row, cache, stage) as (url, sha), uproot.open(url) as f:
            events = f["events"]
            by_name = {v: k for k, v in reader._id_map(f).items()}
            files.append({"url": row["url"], "sha256": sha, "events": events.num_entries})
            for start in range(0, events.num_entries, step):
                stop = min(start + step, events.num_entries)

                def col(k):
                    return events[k].array(entry_start=start, entry_stop=stop)

                generators = reader._generator(events, start, stop, by_name["MCParticles"])
                keep = col("MCParticles.generatorStatus") != 0
                vtx = col("MCParticles.vertex")[keep].to_list()
                end = col("MCParticles.endpoint")[keep].to_list()
                charges = col("ReconstructedParticles.charge").to_list()
                pv = col("PrimaryVerticesAMVF.type").to_list()
                for i, parts in enumerate(generators):
                    out = truth.classify(parts, allow_slight_vertex=True)
                    counts["events"] += 1
                    counts["events_with_stored_primary_AMVF"] += bool(pv[i])
                    if out["status"] == "ok":
                        legs = (out["tau_minus"], out["tau_plus"])
                        three = [p for p in legs if p["mode"] == "h" and p["prongs"] == 3]
                        counts["true_hadronic_three_prong_legs"] += len(three)
                        counts["events_with_true_hadronic_three_prong_leg"] += bool(three)
                        counts["three_prong_visible_pT_ge_5_GeV"] += sum(
                            math.hypot(*p["visible_p4"][:2]) >= 5 for p in three)
                    for j, p in enumerate(parts):
                        if abs(p["pdg"]) != 15 or p["status"] != 2:
                            continue
                        counts["status2_tau"] += 1
                        counts["status2_tau_pT_ge_10_GeV"] += math.hypot(p["px"], p["py"]) >= 10
                        def distance(point):
                            return math.dist([vtx[i][j][k] for k in "xyz"],
                                             [point[k] for k in "xyz"])
                        counts["displaced_tau_endpoint"] += distance(end[i][j]) > DISPLACEMENT_MM
                        daughters = [k for k, q in enumerate(parts) if j in q["parents"]]
                        counts["tau_with_recorded_generator_daughters"] += bool(daughters)
                        counts["tau_with_any_displaced_daughter_production_vertex"] += any(
                            distance(vtx[i][k]) > DISPLACEMENT_MM for k in daughters)
                for name, stat in vertices.items():
                    begins = col(name + ".associatedParticles_begin").to_list()
                    ends = col(name + ".associatedParticles_end").to_list()
                    ids = col("_" + name + "_associatedParticles.collectionID").to_list()
                    indices = col("_" + name + "_associatedParticles.index").to_list()
                    for m, group in enumerate(begins):
                        stat["events_with_vertex"] += bool(group)
                        for b, e in zip(group, ends[m], strict=True):
                            stat["vertices"] += 1
                            ok = check_vertex(b, e, ids[m], indices[m], by_name["ReconstructedParticles"], charges[m])
                            stat["valid_vertex_particle_links"] += ok
                            if ok:
                                stat[f"with_{e-b}_charged_particle_links"] += 1
    return dict(sample=selection["sample"], threshold_mm=DISPLACEMENT_MM, files=files,
                counts=dict(counts), vertices={k: dict(v) for k, v in vertices.items()})


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--selection", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    io = ap.add_mutually_exclusive_group()
    io.add_argument("--cache", type=Path)
    io.add_argument("--stage", action="store_true")
    args = ap.parse_args()
    result = audit(json.loads(args.selection.read_text()), args.cache, args.stage)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
