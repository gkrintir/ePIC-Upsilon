#!/usr/bin/env python3
"""Project the Yee Bethe–Heitler continuum using EpIC generator weights."""
import argparse
import csv
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO))
from inputs.list_bh_files import file_urls, sample_name

BENCHMARK = REPO / "analysis/config/bh_generator_benchmark.json"
MASS_EDGES = np.linspace(8.0, 12.0, 161)
MASS_REFERENCE = (REPO / "paper/figure28_inputs/paper_figures/mass_efficiency"
                  / "mass_reference/upsilon_es_reconstruction_mass.csv")


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as source:
        for block in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def counts_array(values, size):
    counts = np.asarray(values)
    if counts.shape != (size,) or counts.dtype.kind not in "iu" or (counts < 0).any():
        raise ValueError("invalid raw histogram")
    return counts


def inspect_template(template):
    setting, helicity = template["setting"], template["helicity"]
    if template["sample"] != sample_name(setting, helicity):
        raise ValueError("sample name disagrees with beam setting or helicity")
    selection = template["selection"]
    if selection not in ("proton-tagged", "inclusive"):
        raise ValueError("unknown Yee selection")
    w_range = [20, 70 if setting == "9x130" else 100]
    if (template["w_range_GeV"] != w_range
            or not np.allclose(template["sigma_epz_range_GeV"], [16.2, 19.8])
            or not np.allclose(template["mass_edges_GeV"], MASS_EDGES, atol=1e-10, rtol=0)):
        raise ValueError("nonstandard reconstructed mass, W or longitudinal balance window")
    counts = counts_array(template["counts"], len(MASS_EDGES) - 1)
    expected_urls = {url: i for i, url in enumerate(file_urls(setting, helicity))}
    # New W templates store only the public catalogue basename. Resolve it to
    # the same production index used by the original full-URL templates.
    expected_urls.update({Path(url).name: i for url, i in list(expected_urls.items())})
    chunks = {}
    for chunk in template["chunks"]:
        index = expected_urls.get(chunk["file"])
        if index is None or index in chunks or chunk["n_generated"] != 1000:
            raise ValueError("unexpected, repeated or incomplete detector chunk")
        chunks[index] = chunk
    if not chunks or template["n_generated"] != 1000 * len(chunks) or counts.sum() > template["n_generated"]:
        raise ValueError("invalid all-generated event denominator")
    for field in ("generated_sumw", "generated_sumw2"):
        if not math.isclose(sum(c[field] for c in chunks.values()), template[field], rel_tol=1e-10):
            raise ValueError("per-file generated weights disagree with total")
    return chunks


def weighted_efficiency(template, rebin=1, bins=slice(None)):
    """Per-bin fraction of all generated TFoam weight and its finite-MC error."""
    counts = np.asarray(template["counts"])[bins]
    selected = np.asarray(template["sumw_bins"], dtype=float)[bins]
    selected_w2 = np.asarray(template["sumw2_bins"], dtype=float)[bins]
    if rebin != 1:
        counts = counts.reshape(-1, rebin).sum(axis=1)
        selected = selected.reshape(-1, rebin).sum(axis=1)
        selected_w2 = selected_w2.reshape(-1, rebin).sum(axis=1)
    generated, generated_w2 = template["generated_sumw"], template["generated_sumw2"]
    for values, total in ((selected, generated), (selected_w2, generated_w2)):
        if (values.shape != counts.shape or not np.all(np.isfinite(values)) or np.any(values < 0)
                or not math.isfinite(total) or total <= 0 or values.sum() > total * (1 + 1e-12)
                or np.any((counts == 0) & (values != 0))):
            raise ValueError("invalid generated or selected sum of TFoam weights")
    if (np.any(selected**2 > counts * selected_w2 * (1 + 1e-10))
            or generated**2 > template["n_generated"] * generated_w2 * (1 + 1e-10)):
        raise ValueError("weighted histogram is inconsistent with the event counts")
    efficiency = selected / generated
    cross_w2 = template.get("sumw2_cross_bins")
    if cross_w2 is not None:
        cross_w2 = np.asarray(cross_w2, dtype=float)[bins]
        if rebin != 1:
            cross_w2 = cross_w2.reshape(-1, rebin).sum(axis=1)
        if (cross_w2.shape != counts.shape or not np.all(np.isfinite(cross_w2))
                or np.any(cross_w2 < selected_w2 * (1 - 1e-10))
                or cross_w2.sum() > generated_w2 * (1 + 1e-10)):
            raise ValueError("invalid cross sum of TFoam weights")
        variance = np.maximum(
            0.0, selected_w2 - 2.0 * efficiency * cross_w2 + efficiency**2 * generated_w2
        ) / generated**2
        return efficiency, variance
    # The numerator events also occur in the denominator of this ratio.
    variance = ((1 - efficiency)**2 * selected_w2
                + efficiency**2 * np.maximum(0, generated_w2 - selected_w2)) / generated**2
    return efficiency, variance


def check_audit(template, audit, chunks):
    if (audit["energy"] != template["setting"].split("-")[0] or audit["helicity"] != template["helicity"]
            or audit["generator"] != "EpIC" or audit["generator_version"] != "1.1.8" or audit["subprocess"] != "BH"
            or audit["n_generated"] != 1_000_000 or len(audit["source_sha256"]) != 64):
        raise ValueError("run audit does not describe this million-event EpIC BH production")
    low, high = audit["observed_pair_mass_range_GeV"]
    if not (8 - 1e-6 <= low < 8.1 and 13.9 < high <= 14 + 1e-6):
        raise ValueError("original run does not span the generated 8–14 GeV mass window")
    if audit["chunk_size"] != 1000:
        raise ValueError("generator and detector chunk sizes differ")
    for field, gen_field in (("generated_sumw", "chunk_sumw"), ("generated_sumw2", "chunk_sumw2")):
        if len(audit[gen_field]) != 1000 or not all(math.isclose(chunk[field], audit[gen_field][index],
                rel_tol=1e-6) for index, chunk in chunks.items()):
            raise ValueError("generator and RECO chunk weights disagree")
    sigma, error = float(audit["sigma_pb"]), float(audit["sigma_error_pb"])
    if not math.isfinite(sigma) or sigma <= 0 or not math.isfinite(error) or error < 0:
        raise ValueError("invalid generator integral or integration error")
    return sigma, error


def core_windows(comparison):
    """Integrate whole reference bins nearest to the fitted mean ± two core widths."""
    audit = json.loads(MASS_REFERENCE.with_name("upsilon_es_reconstruction_audit.json").read_text())
    edges = np.array(comparison["mass_edges_GeV"])
    windows = {}
    for state, fit in audit["states"].items():
        mean, sigma = fit["fitted_mean_GeV"], fit["fitted_sigma_core_GeV"]
        lo, hi = (int(np.argmin(np.abs(edges - bound))) for bound in (mean - 2*sigma, mean + 2*sigma))
        windows[state] = dict(mass_GeV=[edges[lo], edges[hi]],
                              signal_state=sum(comparison[state][lo:hi]),
                              bh_expected=sum(comparison["bh_expected"][lo:hi]))
    return windows


def compare_figure28(setting, selection, luminosity, result, counts):
    if (setting, selection) != ("9x275-hiacc", "proton-tagged"):
        raise ValueError("the stored rematched signal uses proton-tagged 9x275-hiacc")
    with MASS_REFERENCE.open() as f:
        rows = list(csv.DictReader(f))
    edges = MASS_EDGES[::2]
    if not (np.allclose([float(r["low"]) for r in rows], edges[:-1])
            and np.allclose([float(r["high"]) for r in rows], edges[1:])):
        raise ValueError("reference signal bin edges differ")
    reference = {s: np.array([float(r["expected_" + s]) for r in rows])
                 for s in ("1S", "2S", "3S")}
    if counts is None:
        comp = {s: (hist / hist.sum()).tolist() for s, hist in reference.items()}
        # Unknown helicity cross sections: show two separately normalized shapes.
        comp["bh_shapes"] = {}
        for h, item in result["components"].items():
            hist = np.asarray(item["selected_fraction"]).reshape(-1, 2).sum(1)
            comp["bh_shapes"][h] = (hist / hist.sum()).tolist() if hist.sum() else None
        comp["convention"] = "unit-area shapes per state and helicity"
    else:
        comp = {s: (hist * luminosity / 2.5).tolist() for s, hist in reference.items()}
        comp["bh_expected"] = counts.reshape(-1, 2).sum(1).tolist()
        comp["signal_plus_bh_expected"] = (np.sum([comp[s] for s in reference], axis=0)
                                            + comp["bh_expected"]).tolist()
        comp["convention"] = "expected selected events per 50 MeV"
    comp.update(mass_edges_GeV=edges.tolist(), signal_source=str(MASS_REFERENCE.relative_to(REPO)),
                signal_source_sha256=sha256(MASS_REFERENCE))
    if counts is not None:
        comp["two_core_width_windows"] = core_windows(comp)
    return comp


def project(paths, generators=None, luminosity=None, figure28=False, generator_benchmark=False):
    templates = [json.loads(path.read_text()) for path in paths]
    chunks = [inspect_template(t) for t in templates]
    if {t["helicity"] for t in templates} != {"hplus", "hminus"} or len(templates) != 2:
        raise ValueError("supply exactly one template per helicity")
    if len({(t["setting"], t["selection"]) for t in templates}) != 1:
        raise ValueError("both helicities must use the same detector optics and selection")
    setting, selection = templates[0]["setting"], templates[0]["selection"]
    audits = {}
    benchmark = None
    if generators and generator_benchmark:
        raise ValueError("select a single normalization source")
    if generators or generator_benchmark:
        if luminosity is None or not math.isfinite(luminosity) or luminosity <= 0:
            raise ValueError("normalization requires a positive luminosity in inverse fb")
    elif luminosity is not None:
        raise ValueError("luminosity requires original run audits or an explicit generator benchmark")
    if generators:
        for path in generators:
            audit = json.loads(path.read_text())
            audits[audit["helicity"]] = audit
        if set(audits) != {"hplus", "hminus"} or len(generators) != 2:
            raise ValueError("supply one original generator run for each helicity")
    if generator_benchmark:
        benchmark = json.loads(BENCHMARK.read_text())
        if (benchmark["status"], benchmark["process"], benchmark["unit"]) != (
                "conditional-generator-benchmark", "ep_elastic_bh_ee", "pb"):
            raise ValueError("unrecognized generator benchmark")

    components = {}
    result = dict(setting=setting, selection=selection, mass_edges_GeV=MASS_EDGES.tolist(),
                  beam="unpolarized (half the luminosity per helicity)", components=components,
                  mode="per-helicity weighted acceptance")
    expected = np.zeros(len(MASS_EDGES) - 1) if (audits or benchmark) else None
    mc_variance = np.zeros(len(MASS_EDGES) - 1)
    comparison_variance = np.zeros((len(MASS_EDGES) - 1) // 2)
    total_mc_variance = total_integral_variance = 0.0
    for path, template, file_chunks in zip(paths, templates, chunks):
        h = template["helicity"]
        eff, variance = weighted_efficiency(template)
        component = dict(template_sha256=sha256(path), n_generated=template["n_generated"],
                         generated_sumw=template["generated_sumw"], raw_counts=template["counts"],
                         selected_fraction=eff.tolist(), fraction_mc_error=np.sqrt(variance).tolist())
        total_eff, total_var = weighted_efficiency(template, rebin=len(eff))
        component.update(selected_fraction_total=total_eff.item(), fraction_mc_error_total=math.sqrt(total_var.item()))
        components[h] = component
        if expected is not None:
            if audits:
                sigma, err = check_audit(template, audits[h], file_chunks)
                component["source_sha256"] = audits[h]["source_sha256"]
            else:
                rate = benchmark["samples"][setting.split("-")[0]][h]
                sigma, err = rate["cross_section_pb"], rate["integration_uncertainty_pb"]
                if not math.isfinite(sigma) or sigma <= 0 or not math.isfinite(err) or err < 0:
                    raise ValueError("invalid conditional generator benchmark")
            exposure = 0.5 * luminosity * 1000  # inverse pb, half the luminosity per helicity
            events = exposure * sigma * eff
            expected += events
            total_mc_variance += (exposure * sigma)**2 * total_var.item()
            total_integral_variance += (exposure * err * total_eff.item())**2
            mc_variance += (exposure * sigma) ** 2 * variance
            if figure28:
                _, variance50 = weighted_efficiency(template, rebin=2)
                comparison_variance += (exposure * sigma) ** 2 * variance50
            component.update(sigma_pb=sigma, sigma_error_pb=err,
                             expected=events.tolist(), sigma_shift_events=(exposure * err * eff).tolist())
    if expected is not None:
        mode = "production-run normalization" if audits else "conditional generator benchmark"
        if benchmark:
            result.update(benchmark_source=str(BENCHMARK.relative_to(REPO)),
                          benchmark_sha256=sha256(BENCHMARK), assumptions=benchmark["assumptions"])
        result.update(mode=mode, luminosity_fb_inv=luminosity,
                      bh_expected=expected.tolist(), bh_template_mc_error=np.sqrt(mc_variance).tolist(),
                      bh_expected_total=float(expected.sum()), bh_template_mc_error_total=math.sqrt(total_mc_variance),
                      bh_integration_error_total=math.sqrt(total_integral_variance))
    if figure28:
        result["figure28"] = compare_figure28(setting, selection, luminosity, result, expected)
        if expected is not None:
            result["figure28"]["bh_template_mc_error"] = np.sqrt(comparison_variance).tolist()
            for window in result["figure28"]["two_core_width_windows"].values():
                low, high = window["mass_GeV"]
                mask = (MASS_EDGES[:-1] >= low) & (MASS_EDGES[1:] <= high)
                variance = 0.
                for template in templates:
                    _, var = weighted_efficiency(template, rebin=int(mask.sum()), bins=mask)
                    scale = 500 * luminosity * components[template["helicity"]]["sigma_pb"]
                    variance += scale**2 * var.item()
                window["bh_template_mc_error"] = math.sqrt(variance)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("templates", nargs=2, type=Path, help="hplus and hminus template JSONs")
    parser.add_argument("--generator", type=Path, action="append", metavar="AUDIT",
                        help="original generator run audit JSON; once per helicity")
    parser.add_argument("--generator-benchmark", action="store_true",
                        help="use the independent high-mass integration with its stated model assumptions")
    parser.add_argument("--lumi", type=float, help="integrated luminosity in inverse fb")
    parser.add_argument("--figure28", action="store_true", help="also compare the stored 9x275 tagged signal")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    try:
        result = project(args.templates, args.generator, args.lumi, args.figure28, args.generator_benchmark)
        args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    except (OSError, ValueError, KeyError, TypeError) as error:
        parser.exit(2, f"{parser.prog}: {error}\n")


if __name__ == "__main__":
    main()
