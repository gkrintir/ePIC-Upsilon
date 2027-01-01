"""Compare visible-tau selections on exactly the same events of one pinned sample."""
import argparse
import csv
from dataclasses import replace
import json
import math
from pathlib import Path

from . import calo, reader, reco, run, truth


_BASE = reco.RecoConfig()
CONFIGS = {
    "baseline": _BASE,
    "cone_0p4": replace(_BASE, prong_cone=0.4),
    "track_pt_0p25": replace(_BASE, min_track_pt=0.25),
    "one_prong_only": replace(_BASE, hadronic_prongs=(1,)),
    "photon_dressed": replace(_BASE, dress_photons=True),
}


class PairedCounts:
    """Each update consumes one generated event and all alternative candidates."""
    def __init__(self):
        self.n = 0
        self.unresolved = 0
        self.rows = {
            (name, c): dict(variation=name, channel=c, generated=0, assigned=0,
                            correct_channel=0, assigned_gain=0, assigned_loss=0,
                            correct_gain=0, correct_loss=0, mass_changed_in_common=0)
            for name in CONFIGS for c in truth.CHANNELS
        }

    def update(self, true_channel, results):
        if true_channel is not None and true_channel not in truth.CHANNELS:
            raise ValueError("unknown truth channel")
        if results.keys() != CONFIGS.keys():
            raise ValueError("must provide every variation for each event")
        self.n += 1
        self.unresolved += true_channel is None
        nominal = results["baseline"]
        for name, candidate in results.items():
            for c in truth.CHANNELS:
                b = nominal["channel"] == c
                v = candidate["channel"] == c
                t = true_channel == c
                r = self.rows[name, c]
                r["generated"] += t
                r["assigned"] += v
                r["correct_channel"] += v and t
                r["assigned_gain"] += v and not b
                r["assigned_loss"] += b and not v
                r["correct_gain"] += v and t and not b
                r["correct_loss"] += b and t and not v
                if b and v and not math.isclose(nominal["mass_visible"], candidate["mass_visible"],
                                               rel_tol=1e-10, abs_tol=1e-10):
                    r["mass_changed_in_common"] += 1

    def results(self):
        return [dict(r, delta_assigned=r["assigned_gain"] - r["assigned_loss"],
                     delta_correct_channel=r["correct_gain"] - r["correct_loss"])
                for r in self.rows.values()]


def study(selection, *, cache=None, stage=False, step=1000, pid_profile="stored"):
    run.validate_selection(selection)
    if pid_profile not in ("stored", "low-deposit") or step < 1 or (stage and cache):
        raise ValueError("invalid study configuration")
    use_calo = pid_profile == "low-deposit"
    paired = PairedCounts()
    files = []
    for row in selection["files"]:
        entries = 0
        with run.source(row, cache, stage) as (url, sha):
            for event in reader.iter_events(url, step_size=step, calo=use_calo):
                if event["entry"] != entries:
                    raise ValueError("missing or repeated event entry")
                t = truth.classify(event["particles"], allow_slight_vertex=True)
                tracks = [calo.low_deposit(p) for p in event["charged"]] if use_calo else event["charged"]
                results = {name: reco.reconstruct(tracks, event["neutral"], config)
                           for name, config in CONFIGS.items()}
                paired.update(t["channel"], results)
                entries += 1
            if not entries:
                raise ValueError(f"no events in {row['url']}")
            files.append(dict(row, events=entries, sha256=sha))
    return dict(sample=selection["sample"], catalogue_commit=selection["catalogue_commit"],
                category="inclusive", pid_profile=pid_profile, events=paired.n,
                unresolved_truth=paired.unresolved, files=files,
                cuts={name: cfg.to_dict() for name, cfg in CONFIGS.items()},
                counts=paired.results())


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--selection", type=Path, required=True)
    parser.add_argument("--out", required=True, type=Path, help="JSON result including source files and cuts")
    parser.add_argument("--csv", type=Path, help="optional compact table")
    parser.add_argument("--step-size", type=int, default=1000)
    parser.add_argument("--pid-profile", choices=("stored", "low-deposit"), default="stored")
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--stage", action="store_true", help="stage each HTTPS file temporarily")
    source.add_argument("--cache", type=Path, help="directory of exact input basenames")
    a = parser.parse_args(argv)
    paths = [a.out] + ([a.csv] if a.csv else [])
    if len({p.resolve() for p in paths}) != len(paths) or any(p.exists() for p in paths):
        parser.error("output files must have distinct, unused paths")
    result = study(json.loads(a.selection.read_text()), cache=a.cache, stage=a.stage,
                   step=a.step_size, pid_profile=a.pid_profile)
    for p in paths:
        p.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    if a.csv:
        with a.csv.open("w", newline="") as f:
            rows = [dict(sample=result["sample"], pid_profile=a.pid_profile, **r) for r in result["counts"]]
            w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
            w.writeheader()
            w.writerows(rows)


if __name__ == "__main__":
    main()
