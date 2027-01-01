"""Reopen every source file flagged for stable tau-decay nonclosure in an audit."""

import argparse
from contextlib import ExitStack
import json
import math
import shlex
from pathlib import Path

import uproot

from . import gen_checks as checks, gen_reader, gen_source
from .run import source


def _delta(child, parent):
    result = [a - b for a, b in zip(child, parent, strict=True)]
    return dict(px_py_pz_E_GeV=result, maxabs_GeV=max(abs(x) for x in result))


def compare_step(particles, parent_index, endpoint_momentum):
    """Compare identical direct daughters with the parent's start and endpoint.

    EDM has no energy-at-endpoint field. The latter E is derived using the
    recorded mass and measured endpoint momentum. A spatial residual is always
    directly testable. The cause of a change in transport is not identified here.
    """
    parent = particles[parent_index]
    daughters = [p for p in particles if parent_index in p["parents"]]
    if not daughters:
        raise ValueError("no generator daughters at the indicated vertex")
    daughter_p4 = checks._sum([checks._p4(p) for p in daughters])
    start = checks._p4(parent)
    ep = {**parent, **{"p" + k: endpoint_momentum[k] for k in "xyz"}}
    end = checks._p4(ep)
    v, w = checks._xyz(parent["vertex"]), checks._xyz(parent["endpoint"])
    return dict(
        parent_pdg=parent["pdg"],
        parent_source_index=parent["source_index"],
        daughter_source_indices=[p["source_index"] for p in daughters],
        daughter_pdgs=[p["pdg"] for p in daughters],
        parent_start_p4_GeV=start,
        parent_endpoint_p4_GeV=end,
        daughters_p4_GeV=daughter_p4,
        parent_flight_mm=math.dist(v, w),
        daughters_minus_start=_delta(daughter_p4, start),
        daughters_minus_endpoint=_delta(daughter_p4, end),
    )


SOURCE_TOLERANCE_GEV = 2e-15


def _resolve_paired_source(raw, source_base):
    run = raw["runs"]
    kv = dict(
        zip(
            run["GPStringKeys"].array()[0].to_list(),
            run["GPStringValues"].array()[0].to_list(),
            strict=True,
        )
    )
    argv = shlex.split(kv["CommandLine"][0])
    name = Path(argv[argv.index("--inputFiles") + 1]).name
    offset = int(argv[argv.index("--skipNEvents") + 1])
    # A mounted or hard-linked copy may also appear at the archive root.
    found = []
    for path in sorted(Path(source_base).rglob(name)):
        if not any(path.samefile(other) for other in found):
            found.append(path)
    if len(found) != 1 or offset < 0:
        raise ValueError(f"expected one exact afterburned source for {name}")
    return name, offset, found[0]


def _source_evidence(
    raw,
    edm_entry,
    particles,
    i,
    source_base,
    *,
    private_details=False,
    _paired_cache=None,
):
    with ExitStack() as local_stack:
        if _paired_cache is not None and "tree" in _paired_cache:
            name = _paired_cache["name"]
            offset = _paired_cache["offset"]
            src = _paired_cache["src"]
            t = _paired_cache["tree"]
        else:
            name, offset, src = _resolve_paired_source(raw, source_base)
            stack = (
                _paired_cache["stack"]
                if _paired_cache is not None and "stack" in _paired_cache
                else local_stack
            )
            hf = stack.enter_context(uproot.open(src))
            t = hf["hepmc3_tree"]
            if _paired_cache is not None:
                _paired_cache.update(name=name, offset=offset, src=src, tree=t)

        row = edm_entry + offset

        def get(k):
            return t[k].array(entry_start=row, entry_stop=row + 1)[0].to_list()

        def scalar(k):
            return int(t[k].array(entry_start=row, entry_stop=row + 1)[0])

        ev = int(
            raw["events"]["EventHeader.eventNumber"].array(
                entry_start=edm_entry, entry_stop=edm_entry + 1
            )[0][0]
        )
        if (
            scalar("event_number") != ev
            or scalar("momentum_unit") != 1
            or scalar("length_unit") != 0
        ):
            raise ValueError("unmatched HepMC event or unexpected source units")
        pdgs, status = get("particles.pid"), get("particles.status")
        if pdgs != [p["pdg"] for p in particles] or status != [
            p["status"] for p in particles
        ]:
            raise ValueError("source/EDM generator particle order or identity differs")
        beg, end, _ = gen_source.graph(
            len(pdgs), len(get("vertices.position.m_v1")), get("links1"), get("links2")
        )
        daughters = [j for j in range(len(pdgs)) if beg.get(j + 1) == end[i + 1]]
        if daughters != [j for j, p in enumerate(particles) if i in p["parents"]]:
            raise ValueError("source/EDM cascade links differ")
        p4 = list(zip(*(get(k) for k in gen_source.P4), strict=True))
        child = checks._sum([p4[j] for j in daughters])
        delta = _delta(child, p4[i])
        if not private_details:
            return delta["maxabs_GeV"], None
        if _paired_cache is not None:
            src_sha = _paired_cache.get("sha256")
            if src_sha is None:
                src_sha = gen_source.sha256(src)
                _paired_cache["sha256"] = src_sha
        else:
            src_sha = gen_source.sha256(src)
        return delta["maxabs_GeV"], dict(
            filename=name,
            sha256=src_sha,
            entry=row,
            event_number=ev,
            momentum_unit="GeV",
            parent_hepmc_id=i + 1,
            daughter_hepmc_ids=[j + 1 for j in daughters],
            parent_p4_GeV=p4[i],
            daughters_p4_GeV=child,
            daughters_minus_parent=delta,
        )


def _public_summary():
    return dict(
        checked_decays=0,
        graph_matches=0,
        component_bound_GeV=SOURCE_TOLERANCE_GEV,
        decays_below_component_bound=0,
    )


def _record_source(item, summary, residual, private_record=None):
    # Only aggregated counts from the original archives enter the public report.
    summary["checked_decays"] += 1
    summary["graph_matches"] += 1
    summary["decays_below_component_bound"] += int(
        residual < summary["component_bound_GeV"]
    )
    if private_record is not None:
        item["paired_hepmc"] = private_record


def _public_sample(audit):
    return dict(
        events=sum(f["events"] for f in audit["files"]),
        flagged_events=0,
        flagged_legs=0,
        threshold_GeV=checks.LIMITS["decay_component_GeV"],
        parent_species_counts={},
        daughter_species_counts={},
        max_start_residual_GeV=None,
        max_endpoint_residual_GeV=None,
        min_K0S_flight_mm=None,
        max_K0S_flight_mm=None,
    )


def _count_species(counts, codes):
    for code in codes:
        key = str(code)
        counts[key] = counts.get(key, 0) + 1


def _accumulate(summary, step):
    """Only an explicit allowlist of scalar reductions leaves the local analysis."""
    summary["flagged_legs"] += 1
    _count_species(summary["parent_species_counts"], [step["parent_pdg"]])
    _count_species(summary["daughter_species_counts"], step["daughter_pdgs"])
    fields = [
        ("max_start_residual_GeV", step["daughters_minus_start"]["maxabs_GeV"], max),
        (
            "max_endpoint_residual_GeV",
            step["daughters_minus_endpoint"]["maxabs_GeV"],
            max,
        ),
    ]
    if step["parent_pdg"] == 310:
        fields.extend(
            (
                ("min_K0S_flight_mm", step["parent_flight_mm"], min),
                ("max_K0S_flight_mm", step["parent_flight_mm"], max),
            )
        )
    for name, value, reducer in fields:
        summary[name] = (
            value if summary[name] is None else reducer(summary[name], value)
        )


def verify(
    audit, *, cache=None, stage=False, source_base=None, step=500, private_details=False
):
    flagged, summary = "tau_stable_nonclosure", _public_sample(audit)
    if source_base is not None:
        summary["pre_geant_source_comparison"] = _public_summary()
    # No list of events, event numbers, file paths, indices, 4-vectors or
    # source-to-detector row mappings is constructed for the default report.
    if private_details:
        summary["local_event_details"] = []
    total_flagged = audit["flag_counts"].get(flagged, 0)
    for record in audit["files"]:
        # Public audits retain optics totals only. Reopen every source file
        # unless a richer local audit positively identifies it as unflagged.
        count = (
            record["flag_counts"].get(flagged, 0) if "flag_counts" in record else None
        )
        if count == 0:
            continue
        before = summary["flagged_events"]
        with source(record, cache, stage) as (url, sha), uproot.open(url) as raw, ExitStack() as paired_stack:
            if record.get("sha256") and sha and record["sha256"] != sha:
                raise ValueError(f"input hash differs from audit: {record['url']}")
            t = raw["events"]
            if t.num_entries != record["events"]:
                raise ValueError("source entry count differs from audit")
            mc_id = gen_reader._table(raw)[gen_reader.LAB]
            paired_cache = {"stack": paired_stack}
            for start in range(0, t.num_entries, step):

                def read(k):
                    return t[k].array(
                        entry_start=start, entry_stop=min(start + step, t.num_entries)
                    )

                gen, _ = gen_reader._frame(read, gen_reader.LAB, mc_id)
                endpoints = None
                for offset_j, particles in enumerate(gen):
                    j = start + offset_j
                    r = checks.inspect_event(particles)
                    if flagged not in r["flags"]:
                        continue
                    if endpoints is None:
                        endpoints = read("MCParticles.momentumAtEndpoint")
                    summary["flagged_events"] += 1
                    pm = endpoints[offset_j]
                    if private_details:
                        steps = []
                    for leg in r["legs"]:
                        if (
                            leg["stable_maxabs_GeV"]
                            <= checks.LIMITS["decay_component_GeV"]
                        ):
                            continue
                        i = leg["worst_cascade"]["parent_index"]
                        p = particles[i]
                        item = compare_step(
                            particles, i, pm[p["source_index"]].to_list()
                        )
                        _accumulate(summary, item)
                        if source_base is not None:
                            residual, private = _source_evidence(
                                raw,
                                j,
                                particles,
                                i,
                                source_base,
                                private_details=private_details,
                                _paired_cache=paired_cache,
                            )
                            _record_source(
                                item,
                                summary["pre_geant_source_comparison"],
                                residual,
                                private,
                            )
                        if private_details:
                            steps.append(
                                dict(
                                    tau_charge=leg["charge"],
                                    tau_stable_maxabs_GeV=leg["stable_maxabs_GeV"],
                                    **item,
                                )
                            )
                    if private_details:
                        summary["local_event_details"].append(
                            dict(
                                file=record["url"],
                                sha256=sha,
                                entry=j,
                                channel=r["channel"],
                                worst_step_per_flagged_leg=steps,
                            )
                        )
        if count is not None and summary["flagged_events"] - before != count:
            raise ValueError(
                f"did not reproduce all flagged entries for {record['url']}"
            )
    if summary["flagged_events"] != total_flagged:
        raise ValueError("file counts differ from aggregate flagged count")
    return summary


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--audit", type=Path, required=True, help="audit.json.gz from gen_validate"
    )
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument(
        "--source-base",
        type=Path,
        help="search this tree for exact original HepMC3 basenames",
    )
    exposure = ap.add_mutually_exclusive_group()
    exposure.add_argument(
        "--aggregate-public",
        action="store_true",
        help="default: emit only counts, ranges and extrema by optics",
    )
    exposure.add_argument(
        "--private-event-details",
        "--private-source-details",
        action="store_true",
        help="local diagnostics only: include detailed detector and optional source event records",
    )
    io = ap.add_mutually_exclusive_group()
    io.add_argument("--cache", type=Path)
    io.add_argument("--stage", action="store_true")
    args = ap.parse_args()
    from .gen_validate import read_audit

    audit = read_audit(args.audit)
    if (
        audit["tolerances"]["decay_component_GeV"]
        != checks.LIMITS["decay_component_GeV"]
    ):
        raise ValueError("recompute audit using the same decay component threshold")
    result = {
        "samples": {
            name: verify(
                value,
                cache=args.cache,
                stage=args.stage,
                source_base=args.source_base,
                private_details=args.private_event_details,
            )
            for name, value in audit["samples"].items()
        }
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
