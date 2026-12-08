"""Produce one unweighted row per generated event of a pinned SLIGHT sample."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from contextlib import contextmanager
import hashlib
from importlib.metadata import version
import json
from pathlib import Path
import shutil
import tempfile
from urllib.request import urlopen

from . import calo, pf, reader, reco, samples, truth
from .observables import CROSSING_ANGLE, MATCH_DR, matched_pair, tagged_kinematics, invisible_balance

MODULES = ("calo", "observables", "pf", "reader", "reco", "run", "truth", "samples")


def digest(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def code_digest():
    return {name: digest(Path(__file__).with_name(name + ".py")) for name in MODULES}


def validate_selection(selection):
    sample = selection["sample"]
    expected = samples.inventory()[sample]
    valid = {f"{base}/{p}": (s, r, p) for p,s,r in expected for base in samples.DOORS.values()}
    metadata = samples.select(sample, limit=1)
    for key in ("source", "catalogue_commit", "subset_sha256_uncompressed", "generator",
                "beam_e_GeV", "beam_p_GeV", "optics", "catalogue_sha256", "files_in_sample"):
        if metadata[key] != selection[key]:
            raise ValueError(f"inconsistent catalogue metadata: {key}")
    used = set()
    for row in selection["files"]:
        item = valid.get(row["url"])
        if not item or item[:2] != (row["size"], row["run"]):
            raise ValueError(f"file not in the pinned {sample} catalogue: {row}")
        if item[2] in used:
            raise ValueError(f"duplicate catalogue input: {item[2]}")
        used.add(item[2])
    if not used:
        raise ValueError("empty file selection")


@contextmanager
def source(row, cache, stage):
    url, size = row["url"], row["size"]
    local = Path(cache) / url.rsplit("/", 1)[1] if cache else None
    if local is not None:
        if local.stat().st_size != size:
            raise ValueError(f"cached file size mismatch: {local}")
        yield str(local), digest(local)
    elif stage:
        if not url.startswith(samples.DOORS["https"] + "/"):
            raise ValueError("--stage requires an HTTPS selection")
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "input.root"
            with urlopen(url, timeout=180) as src, path.open("wb") as dest:
                shutil.copyfileobj(src, dest)
            if path.stat().st_size != size:
                raise IOError(f"incomplete download: {url}")
            yield str(path), digest(path)
    else:
        yield url, None


def event_row(event, config, sample, url):
    t = truth.classify(event["particles"], allow_slight_vertex=True)
    tracks = event["charged"]
    if config["pid_profile"] == "low-deposit":
        tracks = [calo.low_deposit(p) for p in tracks]
    r = reco.reconstruct(tracks, event["neutral"], config["cuts"])
    beams = (sample["beam_e_GeV"], sample["beam_p_GeV"])
    detector = tagged_kinematics(event["tagger_electrons"], event["recoil_protons"], *beams)
    flow = pf.pf_balance(event, *beams)
    return dict(file=url, entry=event["entry"], truth=t, reco=r, matched=matched_pair(t, r),
                proton_tag=event["proton_tag"], kinematics=truth.kinematics(event["particles"]),
                detector_kinematics=detector, pf_balance=flow,
                invisible=invisible_balance(t, r, detector, flow))


def _process(job):
    row, part, config, sample, cache, stage, step = job
    truth_counts, reco_counts, pid_counts = Counter(), Counter(), Counter()
    n = 0
    with source(row, cache, stage) as (url, sha), Path(part).open("wb") as stream:
        for e in reader.iter_events(url, step_size=step, calo=config["pid_profile"]=="low-deposit",
                                    proton_beam_energy=sample["beam_p_GeV"]):
            if e["entry"] != n:
                raise ValueError("missing or unordered event in reader")
            for p in e["charged"]:
                pid_counts[str(p["pdg"])] += 1
            data = event_row(e, config, sample, row["url"])
            stream.write((json.dumps(data, separators=(",", ":"), allow_nan=False)+"\n").encode())
            n += 1
            truth_counts[data["truth"]["channel"] or "unresolved"] += 1
            reco_counts[data["reco"]["channel"] or "missed"] += 1
    if not n:
        raise ValueError(f"empty RNTuple {row['url']}")
    return {**row, "sha256":sha, "events":n, "truth_counts":dict(truth_counts),
            "reco_counts":dict(reco_counts), "stored_charged_pid_counts":dict(pid_counts)}


def analyze(selection, out, *, pid_profile="stored", cuts=None, cache=None, stage=False, jobs=1, step=1000):
    validate_selection(selection)
    if jobs <= 0 or step <= 0 or (cache and stage) or pid_profile not in ("stored","low-deposit"):
        raise ValueError("invalid read or PID configuration")
    cfg = reco.RecoConfig(**(cuts or {}))
    # Drop subset-specific fields so that shards of the same sample are comparable.
    meta = {k:v for k,v in selection.items() if k not in ("files","offset","stride","limit","base")}
    config = {"pid_profile":pid_profile, "cuts":cfg.to_dict(), "matching_delta_r":MATCH_DR,
              "nominal_crossing_angle_rad":CROSSING_ANGLE,
              "muon_hypothesis":calo.PROFILE if pid_profile=="low-deposit" else None}
    out = Path(out)
    if out.exists():
        raise FileExistsError(f"choose a fresh run directory: {out}")
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        dest = Path(tmp)/"run"
        dest.mkdir()
        tasks = [(row, Path(tmp)/f"{i}.jsonl", config, meta, cache, stage, step)
                 for i,row in enumerate(selection["files"])]
        if jobs == 1:
            stats = [_process(task) for task in tasks]
        else:
            with ProcessPoolExecutor(max_workers=jobs) as pool:
                stats = list(pool.map(_process, tasks))
        with (dest/"events.jsonl").open("wb") as f:
            for task in tasks:
                with task[1].open("rb") as part:
                    shutil.copyfileobj(part, f)
                task[1].unlink()
        summary = dict(schema_version=1, sample=meta["sample"], metadata=meta, config=config,
                       analysis_sha256=code_digest(), files=stats, n_files=len(stats),
                       n_events=sum(x["events"] for x in stats), events_sha256=digest(dest/"events.jsonl"),
                       software={p:version(p) for p in ("awkward","uproot","numpy")})
        (dest/"summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n")
        dest.rename(out)
    return summary


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--selection", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--pid-profile", choices=("stored","low-deposit"), default="stored")
    p.add_argument("--cuts", type=Path, help="JSON object with RecoConfig field overrides")
    p.add_argument("--step-size", type=int, default=1000, help="entries per read")
    p.add_argument("--jobs", type=int, default=1, help="number of files in parallel")
    src = p.add_mutually_exclusive_group()
    src.add_argument("--cache", type=Path, help="directory containing exact input basenames")
    src.add_argument("--stage", action="store_true", help="temporarily download each HTTPS input in full")
    args = p.parse_args(argv)
    cuts = json.loads(args.cuts.read_text()) if args.cuts else {}
    out = analyze(json.loads(args.selection.read_text()),args.out,pid_profile=args.pid_profile,
                  cuts=cuts,cache=args.cache,stage=args.stage,jobs=args.jobs,step=args.step_size)
    print(f"{out['sample']}: {out['n_events']} events in {out['n_files']} files")


if __name__ == "__main__":
    main()
