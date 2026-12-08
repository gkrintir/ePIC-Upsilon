"""Independently audit the generator content of pinned detector files, before any reco selection."""
import argparse
from array import array
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import tempfile

import numpy as np

from . import gen_checks, gen_decays, gen_reader, gen_report, truth
from .run import digest, source, validate_selection

QUANTILE_CAP = 65536
AUDIT_MODULES = ("gen_validate", "gen_checks", "gen_reader", "gen_decays", "gen_report", "truth", "samples", "run")
TAIL_METRICS = ("tau_direct_maxabs_GeV", "tau_stable_maxabs_GeV", "exclusive_maxabs_GeV",
                "exclusive_stable_maxabs_GeV", "worst_cascade_maxabs_GeV")


def code_receipt():
    return {n: digest(Path(__file__).with_name(n + ".py")) for n in AUDIT_MODULES}


class Statistics:
    """Exact counts, extrema and sums. Quantiles are exact for up to 65,536 observations.

    For larger selections keep entries with the smallest independent random keys.
    Separate deterministic seeds per file make the sample independent of worker count.
    """
    def __init__(self, cap=QUANTILE_CAP):
        self.cap = cap
        self.n = self.missing = self.zero = 0
        self.low, self.high, self.total = math.inf, -math.inf, 0.
        self.value = np.empty(0, dtype=float)
        self.priority = np.empty(0, dtype=float)

    def add(self, values, empty_events, rng):
        a = np.asarray(values, dtype=float)
        self.missing += empty_events
        if not a.size:
            return
        if not np.isfinite(a).all():
            raise ValueError("nonfinite generator check")
        self.n += a.size
        self.zero += int(np.count_nonzero(a == 0))
        self.low, self.high = min(self.low, float(a.min())), max(self.high, float(a.max()))
        self.total += math.fsum(a)
        self.priority = np.concatenate((self.priority, rng.random(a.size)))
        self.value = np.concatenate((self.value, a))
        if self.value.size > self.cap:
            use = np.argpartition(self.priority, self.cap-1)[:self.cap]
            self.priority, self.value = self.priority[use], self.value[use]

    def result(self):
        qq = np.quantile(self.value, [.05, .5, .95]).tolist() if self.n else [None]*3
        return dict(n=self.n, missing_events=self.missing, exact_zero=self.zero,
                    min=self.low if self.n else None, max=self.high if self.n else None,
                    mean=self.total/self.n if self.n else None,
                    q05=qq[0], median=qq[1], q95=qq[2], quantile_entries=len(self.value))


def keep_worst(store, name, value, details, limit=3):
    rows = store.setdefault(name, [])
    if len(rows) < limit or value > rows[-1]["value"]:
        rows.append(dict(value=value, **details))
        rows.sort(key=lambda d: (-d["value"], d["file"], d["entry"]))
        del rows[limit:]


def inspect_file(args):
    row, cache, stage, step = args
    distributions = gen_report.GenDistributions()
    decays = gen_decays.DecayCheck()
    values = {k: array("d") for k in gen_checks.METRICS}
    missing = Counter()
    flags, categories, header, frame, mismatch = (Counter() for _ in range(5))
    frame_max = {}
    worst, examples, nu_counts = {}, {}, Counter()
    n = 0
    with source(row, cache, stage) as (location, sha):
        for e in gen_reader.iter_gen_events(location, step_size=step):
            if e["entry"] != n:
                raise ValueError("missing or out-of-order generator entry")
            n += 1
            a = gen_checks.inspect_event(e["particles"])
            standard = truth.classify(e["particles"], allow_slight_vertex=True)
            decays.add(standard, e["particles"])
            distributions.add(a["channel"], a["metrics"])
            categories[a["status"]] += 1
            categories["source/" + str(a["source"])] += 1
            categories["channel/" + str(a["channel"])] += 1
            ref = dict(file=row["url"], entry=e["entry"], header=e["header"], channel=a["channel"])
            if a["channel"] != standard["channel"]:
                mismatch[f'{a["channel"]} vs {standard["channel"]}'] += 1
            for k, vals in a["metrics"].items():
                missing[k] += not vals
                values[k].extend(vals)
                if vals and k in TAIL_METRICS:
                    keep_worst(worst, k, max(vals), {**ref, "cascades":[leg.get("worst_cascade") for leg in a["legs"]]})
            for name in a["flags"]:
                flags[name] += 1
                examples.setdefault(name, ref)
            for leg in a["legs"]:
                for kind in ("primary_neutrinos", "stable_neutrinos"):
                    key = f"{leg['mode']}/{kind}/" + ",".join(
                        f"{pdg}x{count}" for pdg,count in sorted(leg[kind].items()))
                    nu_counts[key] += 1
            hdr = e["header"]
            if hdr is None:
                header["missing"] += 1
            else:
                header["present"] += 1
                header["zero_scalar"] += hdr["weight"] == 0
                header["nonfinite_scalar"] += not math.isfinite(hdr["weight"])
                header["empty_vector"] += not hdr["weights"]
            fc = e["frame_check"]
            frame["missing_headon"] += fc["headon"] is None
            frame["content_mismatches"] += fc["same_particle_content"] is False
            for k,v in (fc["delta"] or {}).items():
                if v is not None:
                    frame[k + "_entries"] += 1
                    frame_max[k] = max(frame_max.get(k,0.), abs(v))
    if not n:
        raise ValueError(f"empty generator input {row['url']}")
    receipt = dict(**row, sha256=sha, events=n, flag_counts=dict(flags),
                   reference_channel_disagreement=sum(mismatch.values()), frame_max_abs=frame_max)
    return dict(receipt=receipt, values=values, missing=missing, flags=flags, categories=categories,
                header=header, frame=frame, mismatch=mismatch, distributions=distributions,
                decays=decays, examples=examples, worst=worst, nu_counts=nu_counts)


def summarize(selection, *, cache=None, stage=False, step=250, jobs=1):
    validate_selection(selection)
    if min(step, jobs) < 1 or (cache and stage):
        raise ValueError("invalid generator read configuration")
    points = {k: Statistics() for k in gen_checks.METRICS}
    distributions = gen_report.GenDistributions()
    decays = gen_decays.DecayCheck()
    totals = defaultdict(Counter)
    frame_max, examples, worst, files = {}, {}, {}, []
    tasks = [(r,cache,stage,step) for r in selection["files"]]
    pool = ProcessPoolExecutor(max_workers=jobs) if jobs > 1 else None
    try:
        for item in (pool.map(inspect_file,tasks) if pool else map(inspect_file,tasks)):
            file = item["receipt"]
            files.append(file)
            # The basename is unique within each pinned sample; no alias or transport dependence.
            seed = hashlib.sha256(file["url"].rsplit("/",1)[1].encode()).digest()[:16]
            rng = np.random.default_rng(int.from_bytes(seed, "big"))
            for k, stats in points.items():
                stats.add(item["values"][k], item["missing"][k], rng)
            for name in ("flags","categories","header","frame","mismatch","nu_counts"):
                totals[name].update(item[name])
            for k,v in file["frame_max_abs"].items():
                frame_max[k] = max(frame_max.get(k,0.),v)
            for k,v in item["examples"].items():
                examples.setdefault(k,v)
            for k,rows in item["worst"].items():
                for r in rows:
                    keep_worst(worst,k,r["value"],{key:v for key,v in r.items() if key!="value"})
            distributions.merge(item["distributions"])
            decays.merge(item["decays"])
    finally:
        if pool:
            pool.shutdown(cancel_futures=True)
    return dict(sample=selection["sample"], n_events=sum(f["events"] for f in files), n_files=len(files),
                files=files, frame={"counts":dict(totals["frame"]), "max_abs_delta":frame_max},
                classification_counts=dict(totals["categories"]), flag_counts=dict(totals["flags"]),
                classification_disagreement=dict(totals["mismatch"]), header_counts=dict(totals["header"]),
                neutrino_topologies=dict(totals["nu_counts"]), first_flagged=examples, worst_events=worst,
                metrics={k:v.result() for k,v in points.items()},
                decays=decays.result(), distributions=distributions.result())


def save_audit(data, directory):
    dest = directory/"gen_validation"
    dest.mkdir(exist_ok=True)
    with (dest/"audit.json.gz").open("wb") as stream, gzip.GzipFile(filename="",fileobj=stream,mode="wb",mtime=0) as out:
        # Publish only setting-level physics results. The separate CSV identifies
        # public detector files and never pairs them to restricted generator inputs.
        omit = {"files", "worst_events", "first_flagged"}
        public = {**data, "samples":{key:{k:v for k,v in item.items() if k not in omit}
                                   for key,item in data["samples"].items()},
                  "public_input_inventory":"files.csv"}
        out.write((json.dumps(public, sort_keys=True, separators=(",",":"), allow_nan=False)+"\n").encode())
    with (dest/"files.csv").open("w",newline="") as f:
        w = csv.writer(f,lineterminator="\n")
        w.writerow(("sample","url","bytes","sha256","events","truth_classifier_disagreements"))
        for name,s in data["samples"].items():
            for r in s["files"]:
                w.writerow((name,r["url"],r["size"],r["sha256"],r["events"],r["reference_channel_disagreement"]))


def read_audit(path):
    """Reattach the public EDM inventory to a setting-level audit for local replay."""
    path = Path(path)
    with gzip.open(path, "rt") as f:
        data = json.load(f)
    if all("files" in item for item in data["samples"].values()):
        return data
    if data.get("public_input_inventory") != "files.csv":
        raise ValueError("missing public EDM inventory")
    inventory = defaultdict(list)
    seen = set()
    with path.with_name("files.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            name, url = row["sample"], row["url"]
            if name not in data["samples"] or url in seen:
                raise ValueError("unknown sample or duplicate public input")
            seen.add(url)
            inventory[name].append(dict(url=url, size=int(row["bytes"]), events=int(row["events"]),
                                        sha256=row["sha256"] or None, reference_channel_disagreement=int(row["truth_classifier_disagreements"])))
    for name, result in data["samples"].items():
        rows = inventory[name]
        if len(rows) != result["n_files"] or sum(r["events"] for r in rows) != result["n_events"]:
            raise ValueError("public file inventory and audit totals differ")
        result["files"] = rows
    return data


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--selection", nargs="+", type=Path, help="one file selection per beam/optics")
    ap.add_argument("--out", type=Path, required=True, help="new output directory")
    ap.add_argument("--jobs",type=int,default=1)
    ap.add_argument("--step-size",type=int,default=250)
    ap.add_argument("--render-audit",type=Path,help="regenerate plots from audit.json.gz without ROOT inputs")
    reader = ap.add_mutually_exclusive_group()
    reader.add_argument("--cache", type=Path)
    reader.add_argument("--stage", action="store_true")
    args = ap.parse_args(argv)
    if bool(args.selection) == bool(args.render_audit):
        ap.error("choose either --selection or --render-audit")
    if args.out.exists():
        ap.error("choose a fresh output directory")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.out.parent) as tmp:
        dest = Path(tmp)/"output"
        dest.mkdir()
        if args.render_audit:
            data = read_audit(args.render_audit)
        else:
            sample_results = {}
            for sel_path in args.selection:
                sel = json.loads(sel_path.read_text())
                if sel["sample"] in sample_results:
                    ap.error("use one selection per optics setting")
                r = summarize(sel,cache=args.cache,stage=args.stage,step=args.step_size,jobs=args.jobs)
                sample_results[r["sample"]]=r
                print(f"{r['sample']}: {r['n_events']} unselected entries",flush=True)
            data=dict(schema_version=2,analysis_sha256=code_receipt(),samples=sample_results,
                      catalogue_commit=sel["catalogue_commit"],tolerances=gen_checks.LIMITS,
                      units={"momentum":"GeV","spatial":"mm","time":"ns"},
                      quantile_method="Exact up to 65,536 observations per metric per sample; deterministic uniform reservoir above this size.")
        save_audit(data, dest)
        gen_report.render(data["samples"], dest)
        dest.rename(args.out)


if __name__ == "__main__":
    main()
