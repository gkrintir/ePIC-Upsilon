"""Concatenate independent file shards of one sample/configuration before reporting."""
import argparse
import hashlib
import json
from pathlib import Path
import tempfile

from .run import validate_selection


def merge(runs, out):
    if not runs:
        raise ValueError("supply at least one run")
    runs = list(map(Path, runs))
    summaries = [json.loads((r/"summary.json").read_text()) for r in runs]
    first = summaries[0]
    records = []
    for s in summaries:
        for key in ("schema_version", "sample", "metadata", "config", "analysis_sha256", "software"):
            if s[key] != first[key]:
                raise ValueError(f"cannot combine different {key}")
        if (not s["files"] or len(s["files"]) != s["n_files"]
                or any(f["events"] <= 0 for f in s["files"])
                or sum(f["events"] for f in s["files"]) != s["n_events"]):
            raise ValueError("inconsistent per-file event totals")
        records.extend(s["files"])
    validate_selection({**first["metadata"], "files":records})  # Also detects root/HTTPS aliases.
    out = Path(out)
    if out.exists():
        raise FileExistsError(f"choose a fresh output directory: {out}")
    out.parent.mkdir(parents=True, exist_ok=True)
    combined = hashlib.sha256()
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        dest = Path(tmp)/"run"
        dest.mkdir()
        with (dest/"events.jsonl").open("wb") as output:
            for run,s in zip(runs,summaries,strict=True):
                check = hashlib.sha256()
                with (run/"events.jsonl").open("rb") as stream:
                    while block := stream.read(1024*1024):
                        check.update(block)
                        combined.update(block)
                        output.write(block)
                if check.hexdigest() != s["events_sha256"]:
                    raise ValueError(f"event checksum mismatch in {run}")
        first = {**first, "files":records, "n_files":len(records),
                 "n_events":sum(s["n_events"] for s in summaries),
                 "events_sha256":combined.hexdigest(), "shards":[s["events_sha256"] for s in summaries]}
        (dest/"summary.json").write_text(json.dumps(first, indent=2)+"\n")
        dest.rename(out)
    return first


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("runs", nargs="+", type=Path)
    p.add_argument("--out", required=True, type=Path)
    args = p.parse_args(argv)
    s = merge(args.runs, args.out)
    print(f"{s['sample']}: merged {s['n_files']} files, {s['n_events']} events")


if __name__ == "__main__":
    main()
