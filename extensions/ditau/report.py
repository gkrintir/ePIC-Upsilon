"""Summarize one unweighted signal run, with the complete generated denominator."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import tempfile

from . import response
from .response import W_EDGES, MASS_EDGES, bin_number, fill, hist, n_bins
from .samples import SAMPLES
from .truth import CHANNELS


CATEGORIES = ("inclusive", "proton_tagged")
ROWS = (*CHANNELS, "unresolved")
COLS = (*CHANNELS, "missed", "tag_unavailable")


def fraction(k, n):
    """Wilson score interval with z=1, conditional on independent unweighted events."""
    if not 0 <= k <= n:
        raise ValueError(f"inconsistent fraction {k}/{n}")
    result = {"n": k, "denominator": n, "fraction": None, "low": None, "high": None}
    if n:
        p = k / n
        center = (p + 0.5 / n) / (1 + 1 / n)
        half = math.sqrt(p * (1 - p) / n + 0.25 / n**2) / (1 + 1 / n)
        result.update(fraction=p, low=0.0 if k == 0 else max(0., center - half),
                      high=1.0 if k == n else min(1., center + half))
    return result


def measured_fraction(k, n, unknown=0):
    """Keep missing tags or matches distinct from a physical failure."""
    if unknown:
        return {"n": k, "denominator": n, "unknown": unknown, "fraction": None,
                "low": None, "high": None,
                "status": "unavailable", "reason": "incomplete information"}
    return {**fraction(k, n), "unknown": 0, "status": "available" if n else "empty"}


def nullable_flag(v, name):
    if v is not None and type(v) is not bool:
        raise ValueError(f"{name} must be true, false or null")
    return v


def build_report(run, *, lumi_fb=None, sigma_tautau_fb=None, normalization_source=None):
    """Read one consistent run in bounded memory. No cross-section data are implicit."""
    if (lumi_fb is None) != (sigma_tautau_fb is None):
        raise ValueError("supply both luminosity and the tau-pair visible cross section")
    for v in (lumi_fb, sigma_tautau_fb):
        if v is not None and (not math.isfinite(v) or v <= 0):
            raise ValueError("normalization values must be finite and positive")
    run = Path(run)
    summary_bytes = (run / "summary.json").read_bytes()
    src = json.loads(summary_bytes)
    sample = src.get("sample")
    if not isinstance(sample, str) or not sample or src.get("schema_version") != 1:
        raise ValueError("expected one named sample and schema_version 1")
    kin = response.create()
    inv = response.create_invisible(ROWS)
    matrix = {cat: {t: dict.fromkeys(COLS, 0) for t in ROWS} for cat in CATEGORIES}
    tag_unknown = Counter()  # unknown tags among potentially accepted candidates by (truth, reco)
    axis_matches = {cat: {r: Counter() for r in CHANNELS} for cat in CATEGORIES}
    spectra = {c: {axis: hist(MASS_EDGES) for axis in ("truth", *CATEGORIES)} for c in ROWS}
    # Per true channel and bin: generated, same-channel inclusive, tagged, and its unknown count.
    wcounts = {c: [[0, 0, 0, 0] for _ in range(n_bins(W_EDGES) + 1)] for c in CHANNELS}
    statuses = Counter()
    tag_states = Counter()
    truth_mass = hist(MASS_EDGES)
    parent_mass = hist(MASS_EDGES)
    reasons, sources, signed_modes, prong_pairs, reco_reasons = (Counter() for _ in range(5))
    submodes = {}
    # Terminal particle multiplicities and intermediate pi0 counts are distinct observables.
    species = {c: {side: {"visible_pdg_counts": Counter(), "neutrino_pdg_counts": Counter()}
                   for side in ("tau_minus","tau_plus")} for c in ROWS}
    matched_correct = {cat: {r: Counter() for r in CHANNELS} for cat in CATEGORIES}
    event_digest = hashlib.sha256()
    n_events = 0
    last_entry = {}
    with (run / "events.jsonl").open("rb") as stream:
        for line_nr, line in enumerate(stream, 1):
            event_digest.update(line)
            try:
                event = json.loads(line)
                file, entry = event["file"], event["entry"]
                if not isinstance(file, str) or not file or type(entry) is not int or entry < 0:
                    raise ValueError("invalid file/entry identity")
                if entry <= last_entry.get(file, -1):
                    raise ValueError(f"repeated or out-of-order entry {entry} in {file}")
                if file not in last_entry:
                    inferred = set(SAMPLES).intersection(Path(file).parts)
                    if inferred and inferred != {sample}:
                        raise ValueError(f"cannot combine {sample} with {sorted(inferred)}")
                last_entry[file] = entry
                truth, reco = event["truth"], event["reco"]
                status, tc, rc = truth["status"], truth["channel"], reco["channel"]
                if not isinstance(status, str) or not status:
                    raise ValueError("invalid truth status")
                if (status == "ok" and tc not in CHANNELS) or (status != "ok" and tc is not None):
                    raise ValueError("truth status and channel disagree")
                if rc is not None and rc not in CHANNELS:
                    raise ValueError(f"unknown reco channel {rc!r}")
                tc = tc or "unresolved"
                tag = nullable_flag(event["proton_tag"], "proton_tag")
                matched = nullable_flag(event["matched"], "matched")
                if matched is True and (rc is None or tc == "unresolved"):
                    raise ValueError("matched candidate without classified truth/reconstruction")
                statuses[status] += 1
                reasons[truth.get("reason") or status] += 1
                sources[truth.get("source") or "unknown"] += 1
                reco_reasons[reco.get("status") or reco.get("reason") or ("selected" if rc else "unclassified")] += 1
                if tc in CHANNELS and truth.get("tau_minus") and truth.get("tau_plus"):
                    minus, plus = truth["tau_minus"], truth["tau_plus"]
                    signed_modes[f"{minus['mode']},{plus['mode']}"] += 1
                    prong_pairs[f"{minus.get('prongs')},{plus.get('prongs')}"] += 1
                minus = (truth.get("tau_minus") or {}).get("submode") or "unknown"
                plus = (truth.get("tau_plus") or {}).get("submode") or "unknown"
                sub_key = (tc, minus, plus)
                if sub_key not in submodes:
                    submodes[sub_key] = {k: 0 for k in ("generated", "assigned_any", "assigned_correct_channel",
                        "tagged_any", "tagged_correct_channel", "tag_unavailable_any", "tag_unavailable_correct_channel",
                        "sum_charged_pions_minus", "sum_charged_kaons_minus", "sum_charged_pions_plus", "sum_charged_kaons_plus")}
                sc = submodes[sub_key]
                sc["generated"] += 1
                for side in ("tau_minus","tau_plus"):
                    leg = truth.get(side) or {}
                    for k in ("visible_pdg_counts", "neutrino_pdg_counts"):
                        species[tc][side][k].update(leg.get(k, {}))
                    for kind in ("charged_pions", "charged_kaons"):
                        sc[f"sum_{kind}_{side[4:]}"] += leg.get(f"n_{kind}", 0)
                if rc is not None:
                    sc["assigned_any"] += 1
                    sc["assigned_correct_channel"] += int(rc == tc)
                    if tag is True:
                        sc["tagged_any"] += 1
                        sc["tagged_correct_channel"] += int(rc == tc)
                    elif tag is None:
                        sc["tag_unavailable_any"] += 1
                        sc["tag_unavailable_correct_channel"] += int(rc == tc)
                tag_states[{True: "tagged", False: "untagged", None: "unavailable"}[tag]] += 1
                fill(truth_mass, truth["mass_upsilon"])
                fill(parent_mass, truth.get("mass_tautau"))
                fill(spectra[tc]["truth"], truth["mass_visible"])
                selected = rc or "missed"
                for cat in CATEGORIES:
                    col = selected
                    if cat == "proton_tagged" and rc is not None and tag is not True:
                        col = "missed" if tag is False else "tag_unavailable"
                    matrix[cat][tc][col] += 1
                    if col in CHANNELS:
                        fill(spectra[col][cat], reco["mass_visible"])
                        state = {True: "matched", False: "unmatched", None: "unavailable"}[matched]
                        axis_matches[cat][col][state] += 1
                        if col == tc:
                            matched_correct[cat][col][state] += 1
                if tag is None and rc is not None:
                    tag_unknown[tc, rc] += 1
                if tc in CHANNELS:
                    idx = bin_number(event["kinematics"]["W"], W_EDGES)
                    wc = wcounts[tc][-1 if idx is None else idx]
                    wc[0] += 1
                    if rc == tc:
                        wc[1] += 1
                        wc[2] += int(tag is True)
                        wc[3] += int(tag is None)
                response.consume(kin, event)
                response.consume_invisible(inv, event, tc)
                n_events += 1
            except (KeyError, TypeError, ValueError) as exc:
                raise ValueError(f"events.jsonl line {line_nr}: {exc}") from exc
    if type(src.get("n_events")) is not int or src["n_events"] != n_events or n_events == 0:
        raise ValueError("empty run or event count inconsistent with summary.json")
    if "events_sha256" in src and src["events_sha256"] != event_digest.hexdigest():
        raise ValueError("events.jsonl checksum disagrees with summary.json")
    if type(src.get("n_files")) is not int or len(last_entry) != src["n_files"]:
        raise ValueError("file count inconsistent with summary.json")
    if "files" in src:
        declared = {f["url"]: f["events"] for f in src["files"]}
        if declared != {url: entry + 1 for url, entry in last_entry.items()} or sum(declared.values()) != n_events:
            raise ValueError("event identities or per-file counts disagree with summary.json")
    stored_pids = Counter()
    for receipt in src.get("files", ()):
        stored_pids.update(receipt.get("stored_charged_pid_counts", {}))
    response.finish_invisible(inv)
    metrics = {}
    projections = {}
    for cat, m in matrix.items():
        tagged = cat == "proton_tagged"
        metrics[cat] = {}
        projections[cat] = {}
        for c in CHANNELS:
            ntruth = sum(m[c].values())
            nsel = sum(m[t][c] for t in ROWS)
            unknown = sum(tag_unknown[t, c] for t in ROWS) if tagged else 0
            diag_unknown = tag_unknown[c, c] if tagged else 0
            ncorr = m[c][c]
            a = axis_matches[cat][c]
            metrics[cat][c] = {
                "same_channel_efficiency": measured_fraction(ncorr, ntruth, diag_unknown),
                "matched_same_channel_efficiency": measured_fraction(
                    matched_correct[cat][c]["matched"], ntruth, diag_unknown + matched_correct[cat][c]["unavailable"]),
                "any_channel_efficiency": measured_fraction(sum(m[c][r] for r in CHANNELS),
                                                            ntruth, m[c]["tag_unavailable"]),
                "same_channel_share_of_selected": measured_fraction(ncorr, nsel, unknown),
                "axis_matched_share_of_known_selections": measured_fraction(
                    a["matched"], nsel, a["unavailable"]),
                "geometric_match_counts": dict(a),
                "selected_fraction_of_generated": measured_fraction(nsel, n_events, unknown),
            }
            if lumi_fb is not None:
                projections[cat][c] = {
                    "selected_reco_yield": None if unknown else lumi_fb * sigma_tautau_fb * nsel / n_events,
                    "correct_channel_yield": None if diag_unknown else lumi_fb * sigma_tautau_fb * ncorr / n_events}
    w = {}
    for c, rows in wcounts.items():
        w[c] = [{cat: measured_fraction(r[1] if cat == "inclusive" else r[2], r[0],
                                         0 if cat == "inclusive" else r[3]) for cat in CATEGORIES} for r in rows]
    return {
        "pid_profile": (src.get("config") or {}).get("pid_profile", "unspecified"),
        "config": src.get("config"), "detector_response": kin, "invisible_response": inv,
        "stored_charged_pid_counts": dict(stored_pids),
        "report_code_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in
                               (Path(__file__), Path(response.__file__))},
        "schema_version": 1, "sample": sample, "generated": n_events,
        "summary_sha256": hashlib.sha256(summary_bytes).hexdigest(), "events_sha256": event_digest.hexdigest(),
        "run_metadata": src.get("metadata", {}), "input_files": src["n_files"],
        "particle_counts_by_true_channel": species,
        "truth_submodes": [{"truth_channel": k[0], "tau_minus": k[1], "tau_plus": k[2], **v}
                           for k, v in sorted(submodes.items())],
        "truth_sources": dict(sources), "truth_reason_counts": dict(reasons),
        "truth_modes_minus_plus": dict(signed_modes), "truth_prongs_minus_plus": dict(prong_pairs),
        "reco_reason_counts": dict(reco_reasons), "tau_pair_truth_mass_GeV": parent_mass,
        "truth_status_counts": dict(statuses), "proton_tag_counts": dict(tag_states),
        "matrix_rows": ROWS, "matrix_columns": COLS, "counts": matrix, "channels": metrics,
        "visible_mass_GeV": spectra, "upsilon_truth_mass_GeV": truth_mass,
        "W_GeV": {"edges": W_EDGES, "bin_order": "underflow, regular, overflow, missing", "efficiencies": w},
        "normalization": None if lumi_fb is None else {
            "luminosity_fb_inverse": lumi_fb, "sigma_times_B_upsilon_to_tautau_fb": sigma_tautau_fb,
            "source": normalization_source, "expected_generated": lumi_fb * sigma_tautau_fb,
            "assumptions": "representative unweighted sample with natural inclusive tau decays and no additional tau branching factor",
            "projections": projections},
    }


def render(report, dest):
    """Make portable figures and a CSV with the exact counts inside the chosen directory."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator
    with (dest / "channel_efficiencies.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(("category", "channel", "metric", "numerator", "denominator", "unknown", "fraction", "low", "high", "status"))
        for cat, by_chan in report["channels"].items():
            for c, metrics in by_chan.items():
                for k, v in metrics.items():
                    if "denominator" in v:
                        w.writerow((cat, c, k, v["n"], v["denominator"], v["unknown"], v["fraction"], v["low"], v["high"], v["status"]))
    with (dest / "truth_submodes.csv").open("w", newline="") as f:
        sub = report["truth_submodes"]
        writer = csv.DictWriter(f, fieldnames=sub[0])
        writer.writeheader()
        writer.writerows(sub)
    title = f"{report['sample']} • PID profile {report['pid_profile']}"
    ch_labels = dict(zip(CHANNELS, ("ee", "eμ", "μμ", "eh", "μh", "hh")))
    fig, axs = plt.subplots(2, 3, figsize=(11, 6), sharex=True, constrained_layout=True)
    for c, ax in zip(CHANNELS, axs.flat):
        for key, name, style in (("truth","generated visible","-"), ("inclusive","reco inclusive","--"),
                                 ("proton_tagged","reco, known tag",":")):
            h = report["visible_mass_GeV"][c][key]
            ax.stairs(h["counts_with_flow"][1:-1], h["edges"], label=name, linestyle=style)
        ax.set_title(ch_labels[c]); ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    axs[0,0].legend(fontsize=8)
    fig.supxlabel("Visible mass [GeV]"); fig.supylabel("MC events / 0.25 GeV")
    fig.suptitle(title)
    fig.savefig(dest / "visible_mass.png", dpi=150); plt.close(fig)
    fig, axs = plt.subplots(2, 1, figsize=(9, 8), constrained_layout=True)
    for cat, ax in zip(CATEGORIES, axs):
        m = report["counts"][cat]
        arr = [[m[r][c] for c in COLS] for r in ROWS]
        vmax = max((max(row) for row in arr), default=0)
        ax.imshow(arr, aspect="auto", vmin=0, vmax=max(1, vmax), cmap="Blues")
        for i, row in enumerate(arr):
            for j, n in enumerate(row):
                ax.text(j, i, str(n), ha="center", va="center", fontsize=8, color="white" if n > vmax*0.6 else "black")
        ax.set_xticks(range(len(COLS)), [ch_labels.get(c,c.replace("_"," ")) for c in COLS])
        ax.set_yticks(range(len(ROWS)), [ch_labels.get(c,c) for c in ROWS])
        ax.set_title(cat.replace("_"," ")+" • raw signal MC counts"); ax.set_ylabel("Truth channel")
    axs[-1].set_xlabel("Reconstructed channel")
    fig.suptitle(title)
    fig.savefig(dest / "migration.png", dpi=150); plt.close(fig)
    fig, axs = plt.subplots(2, 3, figsize=(11, 6), sharex=True, sharey=True, constrained_layout=True)
    for c, ax in zip(CHANNELS, axs.flat):
        by_bin = report["W_GeV"]["efficiencies"][c]
        for cat in CATEGORIES:
            xx, yy, lo, hi = [], [], [], []
            for left, right, row in zip(W_EDGES, W_EDGES[1:], by_bin[1:-2]):
                v = row[cat]
                if v["fraction"] is None: continue
                xx.append((right+left)/2); yy.append(v["fraction"])
                lo.append(max(0, v["fraction"]-v["low"])); hi.append(max(0, v["high"]-v["fraction"]))
            ax.errorbar(xx, yy, yerr=[lo,hi], fmt="o" if cat=="inclusive" else "x", label=cat.replace("_"," "))
        ax.set_title(ch_labels[c]); ax.set_ylim(-0.06, 1.06)
    axs[0,0].legend(fontsize=8)
    fig.supxlabel("Generated W [GeV]"); fig.supylabel("Same-channel efficiency")
    fig.suptitle(title)
    fig.savefig(dest / "efficiency_w.png", dpi=150); plt.close(fig)


    response.plot(report["detector_response"], plt, dest, title)
    response.plot_invisible(report["invisible_response"], plt, dest, title)


def write_report(run, out, **kwargs):
    report = build_report(run, **kwargs)
    out = Path(out)
    if out.exists():
        raise FileExistsError(f"choose a fresh report directory: {out}")
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        dest = Path(tmp) / "report"; dest.mkdir()
        (dest / "report.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
        render(report, dest)
        lines = ["# Υ(1S) → ττ signal simulation", "",
                 f"Sample `{report['sample']}` has {report['generated']:,} processed events in {report['input_files']:,} input files. The reconstruction PID profile is **{report['pid_profile']}**.", "",
                 "| Channel | Generated truth | Same-channel inclusive | Same-channel proton-tagged |",
                 "|---|---:|---:|---:|"]
        for c in CHANNELS:
            vals = [report["channels"][k][c]["same_channel_efficiency"] for k in CATEGORIES]
            den = vals[0]["denominator"]
            def label(v):
                return f"{v['n']:,} ({v['fraction']:.1%})" if v["fraction"] is not None else v["status"]
            lines.append(f"| {c} | {den:,} | {label(vals[0])} | {label(vals[1])} |")
        pid_counts = report["stored_charged_pid_counts"]
        if pid_counts:
            nmu = sum(pid_counts.get(code, 0) for code in ("13", "-13"))
            lines.extend(["", f"The input stores {nmu:,} muon PID assignments among {sum(pid_counts.values()):,} reconstructed charged particles."])
        if report["pid_profile"] == "low-deposit":
            lines.extend(["", "This profile assigns a muon hypothesis to qualifying tracks with low matched calorimeter energy. "
                          "Pions can pass this selection. It has no independent muon identification calibration."])
        lines.extend(["", "## Channel composition in the signal sample", "",
                      "| Assigned channel | Inclusive candidates | Correct truth channel | Correct truth channel and both axes matched |",
                      "|---|---:|---:|---:|"])
        for c in CHANNELS:
            v = report["channels"]["inclusive"][c]
            share = v["same_channel_share_of_selected"]
            share_label = "—" if share["fraction"] is None else f"{share['n']:,} ({share['fraction']:.1%})"
            matched = v["matched_same_channel_efficiency"]
            lines.append(f"| {c} | {share['denominator']:,} | {share_label} | {matched['n']:,} |")
        lines.extend(["", "The inclusive and proton-tagged efficiencies use all resolved generated events in that channel, including events without a candidate. "
                      "The selected fraction of all generated events includes unresolved truth and is available in the CSV. "
                      "The same-channel share measures classification within this signal sample. Backgrounds and data are absent. "
                      "A correct channel assignment can occur without a match to both simulated tau decays. Matching requires both reconstructed leg axes to lie within ΔR < 0.3 of the visible truth axes of the corresponding charge. This measures geometric agreement.",
                      "", "A missing tag makes affected tagged efficiencies unavailable. Confirmed tags alone enter the tagged mass histogram. "
                      "The matrix explicitly retains unknown tags on reconstructed candidates and unresolved truth. "
                      "The 68.27% Wilson intervals describe unweighted Monte Carlo counting statistics. The signed decay pairs in truth_submodes.csv retain the hadronic prong and π⁰ composition, including rare combinations. Correct-channel counts there refer to the broad e, μ and h assignments.",
                      "", "The mass overlays group generated events by truth channel and reconstructed events by assigned channel. "
                      "Neutrinos are omitted from visible mass. Histogram flow bins, missing masses, and W bins outside the displayed range are recorded in report.json.",
                      "", "![Visible mass](visible_mass.png)", "", "![Channel migration](migration.png)", "", "![Efficiency versus W](efficiency_w.png)", "",
                      "The detector response plots compare truth with tagged scattered-electron kinematics (electron method for W and Q²) and recoil-proton |t|. "
                      "The e′p′ double tag gives the signed missing mass², including the invisible decay products. The visible-mass residual uses reconstructed minus generated visible mass. "
                      "Each response counts all input events and separately records both values present, truth only, detector only, or neither. The plots show in-range bins. "
                      "See detector_response in report.json for all flows and missing values. No unfolding or cross-section fit is performed.",
                      "", "![Kinematic diagnostics](kinematics.png)"])
        lines.extend(["", "## Neutrino-system diagnostics", "",
                      "For each event, the generator target is the sum of the neutrinos from the two tau decays. "
                      "The tagged estimate subtracts the scattered electron, recoil proton and both reconstructed visible legs from the initial ep four-vector. "
                      "The separate particle-flow estimate requires the same e′ and p′ tags and sums the measured EFZero final state. Both estimates are sensitive to acceptance losses and incomplete particle reconstruction. "
                      "Neither estimate determines the individual neutrino four-vectors. Missing entries remain in the generated denominator.",
                      "", "| True channel | Generated | Tagged missing pT with truth | PF missing pT with truth | Tagged missing mass² with truth | PF missing mass² with truth |",
                      "|---|---:|---:|---:|---:|---:|"])
        for channel in ROWS:
            groups = [report["invisible_response"][k]["by_true_channel"][channel] for k in response.INV_MODE]
            eligible = [sum(g["residual"]["counts_with_flow"]) for g in groups]
            if groups[0]["generated"] or channel in CHANNELS:
                lines.append("| "+" | ".join([channel, f"{groups[0]['generated']:,}", *(f"{v:,}" for v in eligible)])+" |")
        common = report["invisible_response"]["common_pt"]["all"]
        if common["tagged"]["n"]:
            lines.extend(["", f"On the {common['tagged']['n']:,} events where both transverse estimators and truth are available, "
                          f"the mean absolute differences in pT magnitude are {common['tagged']['mean_absolute_residual_GeV']:.3f} GeV "
                          f"(tagged) and {common['pf']['mean_absolute_residual_GeV']:.3f} GeV (PF). "
                          "The unconditioned response plots cover different event populations."])
        lines.extend(["", "Residual histograms are split by true channel in report.json. Signed missing mass² values are retained.",
                      "", "![Invisible-system response](invisible.png)"])
        lines.extend(["", "## Generated phase-space coverage", "",
                      "| Quantity | Both values | Truth only | Detector only | Neither | Paired / all generated |",
                      "|---|---:|---:|---:|---:|---:|"])
        for key, label in (("W_GeV", "W"), ("Q2_GeV2", "Q²"), ("abs_t_GeV2", "|t|"),
                           ("visible_mass_GeV", "Visible mass")):
            a = report["detector_response"][key]["availability"]
            label = label.replace("|", "\\|")
            lines.append(f"| {label} | {a['both']:,} | {a['truth_only']:,} | {a['detector_only']:,} | "
                         f"{a['neither']:,} | {a['both']/report['generated']:.1%} |")
        mx = report["detector_response"]["double_tag_MX2_GeV2"]
        lines.extend(["", f"The double-tag missing mass² is available in {sum(mx['counts_with_flow']):,} of "
                      f"{report['generated']:,} generated events ({mx['missing']:,} missing).",
                      "", "## Reconstruction outcomes", "", "| Outcome | Events |", "|---|---:|"])
        for status, count in sorted(report["reco_reason_counts"].items(), key=lambda x: -x[1]):
            lines.append(f"| {status.replace('_', ' ')} | {count:,} |")
        if report["normalization"] is None:
            lines.extend(["", "No absolute yield has been inferred."])
        else:
            p = report["normalization"]
            lines.extend(["", f"The optional projection uses {p['luminosity_fb_inverse']:g} fb⁻¹ and "
                          f"σ(ep → epΥ) × B(Υ → ττ) = {p['sigma_times_B_upsilon_to_tautau_fb']:g} fb. "
                          "It assumes the processed events represent the generated phase space and the tau decay mixture. "
                          "Expected counts by channel are in report.json."])
        (dest / "report.md").write_text("\n".join(lines) + "\n")
        dest.rename(out)
    return report


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run", type=Path, required=True, help="one run containing events.jsonl and summary.json")
    p.add_argument("--out", type=Path, required=True, help="new output directory")
    p.add_argument("--lumi-fb", type=float, help="integrated luminosity [fb^-1]")
    p.add_argument("--sigma-tautau-fb", type=float, help="σ(ep→epΥ) times B(Υ→ττ) [fb], before tau decays")
    p.add_argument("--normalization-source", help="provenance for the optional tau-pair cross section")
    args = p.parse_args(argv)
    try:
        report = write_report(args.run, args.out, lumi_fb=args.lumi_fb, sigma_tautau_fb=args.sigma_tautau_fb,
                              normalization_source=args.normalization_source)
    except (OSError, ValueError) as exc:
        p.exit(2, f"{exc}\n")
    print(f"Wrote {args.out}/report.md for {report['generated']} generated events")


if __name__ == "__main__":
    main()
