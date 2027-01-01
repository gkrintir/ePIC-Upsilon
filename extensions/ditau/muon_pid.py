"""Validate the low-deposit muon hypothesis using τ-daughter truth labels.

This independent track-level study never feeds an MC label to the selector.
It uses the production's explicit reconstructed-particle → MCParticle links.
"""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
from itertools import islice
import json
import math
from pathlib import Path

import awkward as ak
import uproot

from . import calo, reader, reco, truth
from .run import source, validate_selection

P_EDGES = (0.0, 0.8, 1.0, 3.0, 5.0, 10.0, math.inf)
ETA_EDGES = (-math.inf, -3.5, -1.01, 0.0, 1.0, 3.5, math.inf)
COUNTERS = ("generated", "generated_fiducial", "no_link", "ambiguous_link",
            "unique_outside_acceptance", "unique_accepted", "accepted_charge_mismatch",
            "accepted_positive_hcal", "stored_mu", "tagged_mu", "tagged_gen_fiducial")


def unique_links(rows, nreco, nmc, reco_id, mc_id):
    """Retain only 1:1 positive links; several rows for one pair are ambiguous too."""
    by_reco, by_mc = defaultdict(list), defaultdict(list)
    diagnostics = Counter()
    for rc, rid, mc, mid, weight in rows:
        if rc != reco_id or mc != mc_id or not (0 <= rid < nreco and 0 <= mid < nmc):
            raise ValueError("invalid MCRecoParticleLink ObjectID")
        if not math.isfinite(weight) or weight < 0:
            raise ValueError("invalid MCRecoParticleLink weight")
        if weight == 0:
            diagnostics["zero_weight_link_rows"] += 1
            continue
        by_reco[rid].append(mid)
        by_mc[mid].append(rid)
    unique = {m: rs[0] for m, rs in by_mc.items()
              if len(rs) == 1 and len(by_reco[rs[0]]) == 1}
    diagnostics.update(reco_tracks_all=nreco, reco_tracks_without_positive_link=nreco-len(by_reco),
                       reco_tracks_ambiguous=len(by_reco)-len(unique))
    return unique, set(by_mc) - unique.keys(), diagnostics


def coordinates(particle):
    x, y, z = (particle[k] for k in ("px", "py", "pz"))
    if not all(math.isfinite(v) for v in (x, y, z)):
        raise ValueError("nonfinite particle momentum")
    pt = math.hypot(x, y)
    return math.hypot(pt, z), math.asinh(z / pt) if pt else math.copysign(math.inf, z), pt


def fiducial(particle, cuts):
    _, eta, pt = coordinates(particle)
    return abs(eta) <= cuts.max_track_abs_eta and pt >= cuts.min_track_pt


def bins(p, eta):
    def find(x, edges):
        for lo, hi in zip(edges, edges[1:]):
            if lo <= x and (x < hi or hi == math.inf):
                return f"[{lo:g},{hi:g})"
        raise ValueError("coordinate out of range")
    pb, eb = find(p, P_EDGES), find(eta, ETA_EDGES)
    yield "all", "", ""
    yield "p", pb, ""
    yield "eta", "", eb
    yield "p_eta", pb, eb
    if p >= 3 and -1.01 <= eta <= 0:
        yield "comparison_region", "[3,inf)", "[-1.01,0]"


def account(event, links, ambiguous, cuts):
    """Group count contributions for one event to preserve within-event correlations."""
    result = defaultdict(Counter)
    classified = truth.classify(event["particles"], allow_slight_vertex=True)
    if classified["status"] != "ok":
        return result, False
    selected = set(classified["tau_minus"]["visible_indices"] + classified["tau_plus"]["visible_indices"])
    for i in selected:
        part = event["particles"][i]
        code = abs(part["pdg"])
        if part["status"] != 1 or code not in (13, 211):
            continue
        species = "mu" if code == 13 else "pi"
        p, eta, _ = coordinates(part)
        idx = part["source_index"]
        gf = fiducial(part, cuts)
        counts = Counter(generated=1, generated_fiducial=int(gf))
        if idx in ambiguous:
            counts["ambiguous_link"] += 1
        elif idx not in links:
            counts["no_link"] += 1
        else:
            track = event["charged"][links[idx]]
            if track["is_tagger_electron"] or not fiducial(track, cuts) or abs(track["charge"]) != 1:
                counts["unique_outside_acceptance"] += 1
            else:
                counts["unique_accepted"] += 1
                counts["accepted_charge_mismatch"] += int(part["charge"] != track["charge"])
                counts["accepted_positive_hcal"] += int((track.get("hcal") or 0) > 0)
                counts["stored_mu"] += int(abs(track["pdg"]) == 13)
                tagged = abs(calo.low_deposit(track)["pdg"]) == 13
                counts["tagged_mu"] += int(tagged)
                counts["tagged_gen_fiducial"] += int(tagged and gf)
        for category in bins(p, eta):
            result[(species, *category)].update(counts)
    return result, True


def file_counts(args):
    row, cache, stage, step = args
    cuts = reco.RecoConfig()
    total = defaultdict(Counter)
    diagnostics = Counter()
    with source(row, cache, stage) as (url, _):
        opts = {"client_kwargs": {"trust_env": True}} if str(url).startswith("https://") else {}
        with uproot.open(url, object_cache=None, array_cache=None, **opts) as handle:
            events = handle["events"]
            ids = {v: k for k, v in reader._id_map(handle).items()}
            ev_iter = reader.iter_events(url, step_size=step, calo=True)
            try:
                for start in range(0, events.num_entries, step):
                    end = min(events.num_entries, start + step)
                    def read(name):
                        return events[name].array(entry_start=start, entry_stop=end)
                    link = "_ReconstructedChargedParticleLinks_"
                    branches = [read(link + endpt + "." + field).to_list()
                                for endpt in ("from", "to") for field in ("collectionID", "index")]
                    weights = read("ReconstructedChargedParticleLinks.weight").to_list()
                    nmc = ak.num(read("MCParticles.generatorStatus"), axis=1).to_list()
                    for j, (ev, *arrays) in enumerate(zip(islice(ev_iter, end-start),
                                                            *branches, weights, nmc, strict=True)):
                        if ev["entry"] != start+j:
                            raise ValueError("misaligned validation events")
                        *objects, n = arrays
                        unique, ambiguous, diag = unique_links(zip(*objects, strict=True), len(ev["charged"]),
                                                                n, ids[reader.CHARGED], ids[reader.MC])
                        diagnostics.update(diag)
                        pieces, ok = account(ev, unique, ambiguous, cuts)
                        diagnostics["events"] += 1
                        diagnostics["unresolved_truth_events"] += int(not ok)
                        for key, c in pieces.items():
                            total[key].update(c)
                            # Sufficient statistics for event-clustered ratio errors.
                            for den in ("generated", "unique_accepted"):
                                total[key]["den2_" + den] += c[den]**2
                                total[key]["cross_" + den] += c[den]*c["tagged_mu"]
                            total[key]["tag2"] += c["tagged_mu"]**2
            finally:
                ev_iter.close()
    return total, diagnostics


def rate(c, den, events):
    n, k = c[den], c["tagged_mu"]
    if not n:
        return "", ""
    p = k/n
    residual2 = c["tag2"] - 2*p*c["cross_"+den] + p*p*c["den2_"+den]
    se = math.sqrt(max(0., residual2)*events/(events-1))/n if events > 1 else None
    return f"{p:.8g}", f"{se:.8g}" if se is not None else ""


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--selection", nargs="+", type=Path, required=True, help="one selection per optics")
    parser.add_argument("--out", type=Path, required=True, help="write CSV and companion .json diagnostics")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--step", type=int, default=500)
    src = parser.add_mutually_exclusive_group()
    src.add_argument("--cache", type=Path)
    src.add_argument("--stage", action="store_true")
    args = parser.parse_args(argv)
    if args.jobs < 1 or args.step < 1:
        parser.error("--step and --jobs must be positive")
    data, all_diag = [], {}
    selections = [json.loads(path.read_text()) for path in args.selection]
    for sel in selections:
        validate_selection(sel)
        sample = sel["sample"]
        if sample in all_diag:
            raise ValueError("select each optics only once")
        total, diag = defaultdict(Counter), Counter()
        tasks = [(r, args.cache, args.stage, args.step) for r in sel["files"]]
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            for result, perfile in pool.map(file_counts, tasks):
                diag.update(perfile)
                for key, counts in result.items():
                    total[key].update(counts)
        all_diag[sample] = {**diag, "files": [r["url"] for r in sel["files"]]}
        for (species, axis, p, eta), c in sorted(total.items()):
            if c["generated"] != sum(c[k] for k in ("no_link", "ambiguous_link", "unique_outside_acceptance", "unique_accepted")):
                raise ValueError("invalid track accounting")
            data.append([sample, species, axis, p, eta, *(c[k] for k in COUNTERS),
                         *rate(c,"unique_accepted",diag["events"]), *rate(c,"generated",diag["events"])])
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["sample","species","axis","truth_p_GeV","truth_eta", *COUNTERS,
                         "rate_given_accepted","se_given_accepted","rate_all_generated","se_all_generated"])
        writer.writerows(data)
    args.out.with_suffix(".json").write_text(json.dumps(all_diag, indent=2)+"\n")


if __name__ == "__main__":
    main()
