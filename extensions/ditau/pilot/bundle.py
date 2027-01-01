"""Freeze six pilot reports from their event rows or replot one saved report offline."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import tempfile

from .. import report, samples


PROFILES = ("stored", "low-deposit")
NAMES = tuple(f"{s}-{profile}" for s in samples.SAMPLES for profile in PROFILES)
LABEL = {
    "exclusive-Upsilon1S-Ditau": "9×130",
    "exclusive-Upsilon1S-hiacc-Ditau": "9×275 high acceptance",
    "exclusive-Upsilon1S-hidiv-Ditau": "9×275 high divergence",
}
ALIAS = {"ee":"ee", "emu":"eμ", "mumu":"μμ", "eh":"eh", "muh":"μh", "hh":"hh"}
HERE = Path(__file__).parent


def write_gzip(path, data):
    """Canonical JSON and a fixed gzip timestamp keep equivalent snapshots byte-identical."""
    raw = json.dumps(data, sort_keys=True, separators=(",", ":"), allow_nan=False).encode() + b"\n"
    path.write_bytes(gzip.compress(raw, compresslevel=9, mtime=0))


def read_saved(directory, name):
    doc = json.loads(gzip.decompress((Path(directory) / (name + ".json.gz")).read_bytes()))
    r = doc["report"]
    if r["sample"] + "-" + r["pid_profile"] != name:
        raise ValueError("saved sample or PID profile disagrees with its name")
    if r["events_sha256"] != doc["run_summary"]["events_sha256"]:
        raise ValueError("saved report disagrees with its run summary")
    return r


def render_saved(directory, name, out):
    """The archived bin counts suffice for every figure. No access to ROOT files is needed."""
    out = Path(out)
    if out.exists():
        raise FileExistsError(f"choose a fresh output directory: {out}")
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        dest = Path(tmp) / "render"
        dest.mkdir()
        data = read_saved(directory, name)
        report.render(data, dest)
        (dest / "report.json").write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
        dest.rename(out)


def percent(r):
    return "—" if r["fraction"] is None else f"{100*r['fraction']:.1f}%"


def make_tables(reports, out):
    fields = ("sample", "pid_profile", "category", "channel", "generated_all", "generated_truth",
              "assigned", "correct_channel", "axis_matched_correct_channel",
              "efficiency", "efficiency_wilson_low", "efficiency_wilson_high",
              "signal_sample_true_channel_share", "share_wilson_low", "share_wilson_high")
    text = ["# Pilot counts by decay channel", "",
            "Each row compares two PID choices on identical reconstructed events. **Efficiency** is the number "
            "assigned to the correct channel divided by the generated count for that channel. **True share** "
            "is the same numerator divided by all signal events assigned to that channel, including migrations. "
            "An em dash means no candidates were assigned. Both quantities below use the inclusive selection.",
            "", "The [CSV](channels.csv) also gives proton-tagged counts, geometric matches and 68.27% "
            "Wilson intervals. The intervals quantify finite simulation statistics within each run.", ""]
    with (out / "channels.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for s in samples.SAMPLES:
            rr = [reports[f"{s}-{p}"] for p in PROFILES]
            n = rr[0]["generated"]
            text += [f"## {LABEL[s]}", "", f"{n:,} generated events. The two columns with counts use the "
                     "reconstructed channel assignment, regardless of truth.", "",
                     "| Channel | Generated truth | Assigned stored | Stored efficiency | Stored true share | "
                     "Assigned low deposit | Low-deposit efficiency | Low-deposit true share |",
                     "|---|---:|---:|---:|---:|---:|---:|---:|"]
            for c in report.CHANNELS:
                metrics = [r["channels"]["inclusive"][c] for r in rr]
                gen = metrics[0]["same_channel_efficiency"]["denominator"]
                row = [ALIAS[c], f"{gen:,}"]
                for m in metrics:
                    share = m["same_channel_share_of_selected"]
                    row.extend([f"{share['denominator']:,}", percent(m["same_channel_efficiency"]), percent(share)])
                text.append("| "+" | ".join(row)+" |")
            text += [""]
            for r in rr:
                for cat in report.CATEGORIES:
                    for c, m in r["channels"][cat].items():
                        e, h = m["same_channel_efficiency"], m["same_channel_share_of_selected"]
                        writer.writerow(dict(zip(fields, (
                            s, r["pid_profile"], cat, c, n, e["denominator"], h["denominator"], e["n"],
                            m["matched_same_channel_efficiency"]["n"], e["fraction"], e["low"], e["high"],
                            h["fraction"], h["low"], h["high"]), strict=True)))
    (out / "comparison.md").write_text("\n".join(text).rstrip() + "\n")


def make_invisible_table(reports, out):
    lines = ["# Total invisible-system comparison", "",
             "The target is the sum of the neutrino four-vectors from both tau decays. "
             "Tagged reconstruction uses the unique scattered electron, recoil proton and both selected visible legs. "
             "The separate particle-flow (PF) estimate uses the same double tag and sums all measured EFZero particles. Undetected visible particles, "
             "lost deposits and the spread of the incoming beams can enter either estimate. "
             "The methods do not determine the individual neutrino momenta.", "",
             "Each setting has 10,000 generated events. Coverage counts require a finite generator target and estimator. "
             "The two mean absolute errors compare pT magnitudes on exactly the same events with both estimates.", "",
             "| Beam and optics | PID | Tagged pT | PF pT | Both estimates | Tagged error [GeV] | PF error [GeV] |",
             "|---|---|---:|---:|---:|---:|---:|"]
    for s in samples.SAMPLES:
        for profile in PROFILES:
            r = reports[f"{s}-{profile}"]["invisible_response"]
            tagged = r["tagged_pt_GeV"]["response"]["availability"]["both"]
            pf = r["pf_pt_GeV"]["response"]["availability"]["both"]
            common = r["common_pt"]["all"]
            n = common["tagged"]["n"]
            errors = [f"{common[m]['mean_absolute_residual_GeV']:.3f}" if n else "—" for m in ("tagged", "pf")]
            lines.append("| "+" | ".join((LABEL[s], profile, f"{tagged:,}", f"{pf:,}", f"{n:,}", *errors))+" |")
    lines.extend(["", "The snapshots retain the full signed missing-mass-squared response, transverse residual histograms "
                  "and truth-channel breakdowns, including counts outside the displayed range. "
                  "A negative reconstructed missing mass squared is preserved.", "",
                  "![9×130 low-deposit invisible response](9x130-low-deposit-invisible.png)", ""])
    (out / "invisible.md").write_text("\n".join(lines))


def freeze(runs, out):
    runs, out = Path(runs), Path(out)
    if out.exists():
        raise FileExistsError(f"choose a fresh snapshot directory: {out}")
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        dest = Path(tmp) / "snapshot"
        dest.mkdir()
        summary = {}
        producer_hashes = None
        files = []
        for s in samples.SAMPLES:
            expected = samples.select(s, stride=100, protocol="https")["files"]
            inputs = None
            for profile in PROFILES:
                name = f"{s}-{profile}"
                folder = runs / name
                src = json.loads((folder / "summary.json").read_text())
                actual = {module: hashlib.sha256((HERE.parent / (module + ".py")).read_bytes()).hexdigest()
                          for module in src["analysis_sha256"]}
                if actual != src["analysis_sha256"] or (producer_hashes is not None and producer_hashes != actual):
                    raise ValueError(f"producer code differs across runs or from this checkout: {folder}")
                producer_hashes = actual
                r = report.build_report(folder)
                if r["sample"] != s or r["pid_profile"] != profile:
                    raise ValueError(f"mislabelled sample/profile in {folder}")
                if [row["url"] for row in src["files"]] != [row["url"] for row in expected]:
                    raise ValueError(f"{folder} is not the exact --stride 100 selection")
                receipt = [(s, row["run"], row["url"], row["size"], row["events"], row["sha256"])
                           for row in src["files"]]
                if any(not row[-1] for row in receipt):
                    raise ValueError(f"unverified input bytes in {folder}")
                if inputs is None:
                    inputs = receipt
                    files.extend(receipt)
                elif inputs != receipt:
                    raise ValueError(f"PID profiles use different inputs for {s}")
                write_gzip(dest / (name + ".json.gz"), {"run_summary": src, "report": r})
                summary[name] = r
        with (dest / "files.csv").open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(("sample", "generator_run", "url", "size_bytes", "events", "sha256"))
            writer.writerows(files)
        with (dest / "truth_submodes.csv").open("w", newline="") as f:
            first = next(iter(summary.values()))["truth_submodes"][0]
            writer = csv.DictWriter(f, fieldnames=("sample", "pid_profile", *first), lineterminator="\n")
            writer.writeheader()
            for r in summary.values():
                writer.writerows({"sample": r["sample"], "pid_profile": r["pid_profile"], **row}
                                 for row in r["truth_submodes"])
        make_tables(summary, dest)
        make_invisible_table(summary, dest)
        # The stored bins can recreate the other figures. Keep a few examples in Git.
        example = "exclusive-Upsilon1S-Ditau-low-deposit"
        render = Path(tmp) / "example"
        render.mkdir()
        report.render(summary[example], render)
        for name in ("migration", "kinematics", "invisible"):
            shutil.copyfile(render / f"{name}.png", dest / f"9x130-low-deposit-{name}.png")
        sums = [f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}\n" for p in sorted(dest.iterdir())]
        (dest / "SHA256SUMS").write_text("".join(sums))
        dest.rename(out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    p = sub.add_parser("render", help="render all figures and export numbers from one saved report")
    p.add_argument("--name", choices=NAMES, required=True)
    p.add_argument("--from-dir", type=Path, default=HERE)
    p.add_argument("--out", type=Path, required=True)
    p = sub.add_parser("freeze", help="assemble snapshots from six matching checked runs")
    p.add_argument("--runs", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = parser.parse_args()
    try:
        if a.action == "render":
            render_saved(a.from_dir, a.name, a.out)
        else:
            freeze(a.runs, a.out)
    except (OSError, ValueError) as exc:
        parser.exit(2, f"{exc}\n")


if __name__ == "__main__":
    main()
