"""Locate the source vertices responsible for a flagged ep four-momentum residual."""

import argparse
import json
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

from .gen_source import graph
from .gen_archive import combine, scan_inputs
from .samples import inventory


def trace(t, entry):
    def get(name):
        return t[name].array(entry_start=entry, entry_stop=entry + 1)[0]

    pdg = get("particles.pid").to_list()
    status = np.asarray(get("particles.status"))
    p4 = np.stack(
        [np.asarray(get(f"particles.momentum.m_v{i}")) for i in range(1, 5)], axis=1
    )
    nv = len(get("vertices.status"))
    begin, end, incoming = graph(
        len(p4), nv, get("links1").to_list(), get("links2").to_list()
    )
    ordered = []
    for v in range(-1, -nv - 1, -1):
        ins = [i - 1 for i in incoming[v]]
        outs = [i - 1 for i, u in begin.items() if u == v]
        res = p4[ins].sum(axis=0) - p4[outs].sum(axis=0)
        ordered.append(
            {
                "vertex": v,
                "incoming_pdg": [pdg[i] for i in ins],
                "outgoing_pdg": [pdg[i] for i in outs],
                "residual_px_py_pz_E_GeV": res.tolist(),
                "maxabs_GeV": float(np.max(np.abs(res))),
            }
        )
    stable = p4[status == 4].sum(axis=0) - p4[status == 1].sum(axis=0)
    all_v = np.sum([v["residual_px_py_pz_E_GeV"] for v in ordered], axis=0)
    if np.max(abs(stable - all_v)) > 1.0e-9:
        raise ValueError(
            "sum over individual vertices disagrees with stable-event closure"
        )
    return {
        "entry": entry,
        "event_number": int(get("event_number")),
        "ep_minus_stable_px_py_pz_E_GeV": stable.tolist(),
        "maxabs_GeV": float(max(abs(stable))),
        "vertices": ordered,
    }


def verify(census, source_root, jobs=1):
    # Derive the allowed run stems from the pinned public catalogue. Submitted
    # directory contents must reproduce the aggregate before inspecting outliers.
    expected = {
        run + ".hepmc3.tree.root" for _, _, run in inventory()[census["sample"]]
    }
    paths = {}
    for path in Path(source_root).rglob("*.hepmc3.tree.root"):
        if path.name not in expected:
            continue
        if path.name in paths and not path.samefile(paths[path.name]):
            raise ValueError("ambiguous original source file")
        paths[path.name] = path
    if len(paths) != census["sources_scanned"]:
        raise ValueError("local published-run count disagrees with aggregate census")
    raw = scan_inputs(sorted(paths.values()), jobs)
    if combine(raw) != census:
        raise ValueError("local source data disagree with aggregate census")
    rows = []
    for addressed in raw:
        n = addressed["counts"]["ep_closure_above_1MeV"]
        if not n:
            continue
        with uproot.open(paths[addressed["file"]]) as h:
            t = h["hepmc3_tree"]
            nums = ak.to_numpy(t["event_number"].array(library="ak"))
            entries = np.flatnonzero(
                np.isin(
                    nums,
                    addressed["first_flagged_event_numbers"]["ep_closure_above_1MeV"],
                )
            )
            if len(entries) != n:
                raise ValueError("incomplete event addresses for source closure flags")
            for entry in entries:
                r = trace(t, int(entry))
                if r["maxabs_GeV"] <= 0.001:
                    raise ValueError("ep closure flag failed to reproduce")
                rows.append(r)
    return rows


def summarize(rows):
    groups = {}
    for r in rows:
        for v in r["vertices"]:
            if v["maxabs_GeV"] <= 1.0e-9:
                continue
            key = tuple(sorted(v["incoming_pdg"])), tuple(sorted(v["outgoing_pdg"]))
            count, peak = groups.get(key, (0, 0.0))
            groups[key] = count + 1, max(peak, v["maxabs_GeV"])
    return {
        "rechecked_events": len(rows),
        "maxabs_ep_residual_GeV": max((r["maxabs_GeV"] for r in rows), default=None),
        "vertex_threshold_GeV": 1.0e-9,
        "contributing_vertices": [
            {
                "incoming_pdg": list(i),
                "outgoing_pdg": list(o),
                "count": n,
                "maxabs_GeV": m,
            }
            for (i, o), (n, m) in sorted(groups.items())
        ],
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("census", nargs="+", type=Path)
    p.add_argument(
        "--source-root",
        type=Path,
        required=True,
        help="one accessible copy of each original beneath this directory",
    )
    p.add_argument(
        "--jobs",
        type=int,
        default=1,
        help="parallel source scans within one optics setting",
    )
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    samples = {}
    for path in a.census:
        result = json.loads(path.read_text())
        name = result["sample"]
        if name in samples:
            p.error("duplicate sample")
        samples[name] = summarize(verify(result, a.source_root, a.jobs))
    a.output.parent.mkdir(parents=True, exist_ok=True)
    with a.output.open("x") as out:
        json.dump(
            {"format": 1, "threshold_GeV": 0.001, "samples": samples},
            out,
            indent=2,
            sort_keys=True,
            allow_nan=False,
        )
        out.write("\n")


if __name__ == "__main__":
    main()
