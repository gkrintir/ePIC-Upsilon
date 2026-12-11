#!/usr/bin/env python3
"""Fit the three dielectron peaks and BH continuum with the native Υ(1S) W response."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO))
from analysis.scripts.background.project_bh import BENCHMARK
from analysis.scripts.background.w_bh import project_benchmark
from analysis.scripts.background.w_mass_fit import (
    build_models, fit_mixture, profile_deviance, profile_interval, smooth_background,
)
from analysis.scripts.background.w_response import unfold_window_counts
from analysis.scripts.background.w_split import check_disjoint_streams

DATA = REPO / "analysis/data/bh_pilot"
STATES = ("1S", "2S", "3S")
HIGH = 4


def fold_mass_shapes(pdfs, response):
    """Build cells per true-W 1S pb and per broad-window event of each local nuisance."""
    templates = np.asarray(pdfs, float)
    matrix = np.asarray(response["response_reco_by_truth"], float)
    pb = np.asarray(response["pb_per_truth_event"], float)
    fraction = np.asarray(response["train_window_fraction"], float)
    feed = np.asarray(response["feed_in_expected"], float)
    n_reco, n_mass, n_states = templates.shape
    if (n_states != 4 or matrix.shape != (n_reco, len(pb))
            or fraction.shape != (n_reco,) or feed.shape != (n_reco,)
            or np.any(pb <= 0) or np.any((fraction <= 0) | (fraction > 1))
            or not np.allclose(templates.sum(axis=1), 1)):
        raise ValueError("Incompatible response, narrow-window fractions or mass PDFs")
    n_true = len(pb)
    design = np.zeros((n_reco, n_mass, n_true + 3 * n_reco))
    for r in range(n_reco):
        design[r, :, :n_true] = np.outer(templates[r, :, 0], matrix[r] / (pb * fraction[r]))
        local = n_true + 3 * r
        design[r, :, local:local + 3] = templates[r, :, 1:]
    offset = templates[:, :, 0] * (feed / fraction)[:, None]
    return design.reshape(n_reco * n_mass, -1), offset.ravel()


def fit_spectrum(means, design, offset, start):
    n = np.asarray(means).ravel()
    fit, dev = fit_mixture(n, design, start, offset)
    interval = profile_interval(n, design, HIGH, fit, offset)
    return dict(native_1S_pb=fit[:5].tolist(), local_2S_3S_BH_yields=fit[5:].reshape(-1, 3).tolist(),
                upper_W_interval_pb=list(interval), deviance=dev), fit


def window_result(signal, response, bh):
    states = {s: np.asarray(signal["states"][s]["heldout"]["in_1s_window_expected"]) for s in STATES}
    background = bh["one_s_window"]
    total = sum(states.values()) + background["expected"]
    after_subtraction = total - background["expected"] - states["2S"] - states["3S"]
    return dict(signal_expected={s: arr.tolist() for s, arr in states.items()},
                bh_expected=background["expected"].tolist(),
                bh_template_mc_sd=np.sqrt(np.diag(background["mc_covariance"])).tolist(),
                bh_integration_sd=np.sqrt(sum(x**2 for x in background["integration_shifts"].values())).tolist(),
                bh_selected_mc_rows={h: x.tolist() for h, x in background["raw_counts"].items()},
                all_candidates_expected=total.tolist(), one_s_purity=(states["1S"] / total).tolist(),
                all_as_1S_pb=unfold_window_counts(response, total).tolist(),
                known_components_subtracted_pb=unfold_window_counts(response, after_subtraction).tolist())


def joint_toys(mean, design, offset, best, rng, n_toys):
    """Generate exact matched-model toys and test the profile at the injected high-W value."""
    values = np.empty(n_toys)
    covered = 0
    for i in range(n_toys):
        counts = rng.poisson(mean)
        fitted, dev = fit_mixture(counts, design, best, offset)
        values[i] = fitted[HIGH]
        fixed_dev = profile_deviance(counts, design, HIGH, best[HIGH], fitted, offset)
        covered += fixed_dev - dev <= 1.
    coverage = covered / n_toys
    return dict(draws=n_toys, injection_pb=float(best[HIGH]), quantiles_16_50_84_pb=np.quantile(
        values, [.16, .5, .84]).tolist(), mean_bias_pb=float(values.mean() - best[HIGH]),
        fraction_at_zero=float(np.mean(values < 1e-6)), delta1_coverage=float(coverage),
        coverage_mc_se=float(np.sqrt(coverage * (1 - coverage) / n_toys)))


def run(signal_path, response_path, calibration, validation, toys, bootstrap, seed):
    if min(toys, bootstrap) < 2:
        raise ValueError("Provide at least two pseudo-experiments and two chunk resamples")
    provenance = check_disjoint_streams(calibration, validation)
    signal, response = (json.loads(p.read_text()) for p in (signal_path, response_path))
    lumi = signal["luminosity_fb_inv"]
    ref = np.asarray(response["native_signal_only_pb"])
    if (lumi != response["luminosity_fb_inv"] or signal["w_edges_GeV"] != response["w_edges_GeV"]
            or response["tuple_sha256"] != signal["states"]["1S"]["tuple_sha256"]):
        raise ValueError("Response and signal inputs must use the same native signal tuple and analysis")
    toy_seed, bootstrap_seed = np.random.SeedSequence(seed).spawn(2)
    train = project_benchmark(calibration, luminosity=lumi)
    check = project_benchmark(validation, luminosity=lumi, bootstrap_draws=bootstrap,
                              rng=np.random.default_rng(bootstrap_seed))
    for bh in (train, check):
        if (not np.array_equal(signal["w_edges_GeV"], bh["w_edges_GeV"])
                or not np.allclose(signal["mass_edges_GeV"], bh["mass_edges_GeV"], rtol=0, atol=1e-10)):
            raise ValueError("Signal and BH template binning differs")
    edges = signal["mass_edges_GeV"]
    heldout = sum(np.asarray(signal["states"][s]["heldout"]["mass_expected"]) for s in STATES)
    pdfs, matched, injected = build_models(signal, train["expected"])
    design, offset = fold_mass_shapes(pdfs, response)
    start = np.r_[ref, injected[:, 1:].ravel()]
    external = heldout + check["expected"]
    samples = {"matched_shape": matched, "raw_calibration": heldout + train["expected"],
               "independent_raw": external,
               "independent_smoothed": heldout + smooth_background(check["expected"], edges)}
    results, fits = {}, {}
    for name, means in samples.items():
        results[name], fits[name] = fit_spectrum(means, design, offset, start)
    bandwidth_test = {}
    for width in (0.05, 0.15):
        alt_shapes = build_models(signal, train["expected"], width)[0]
        alt_design, alt_offset = fold_mass_shapes(alt_shapes, response)
        bandwidth_test[str(width)] = fit_spectrum(external, alt_design, alt_offset, start)[0]
    reversed_shapes = build_models(signal, check["expected"])[0]
    reversed_design, reversed_offset = fold_mass_shapes(reversed_shapes, response)
    results["independent_reverse"] = fit_spectrum(samples["raw_calibration"], reversed_design,
                                                  reversed_offset, start)[0]
    windows = {k: window_result(signal, response, bh) for k, bh in
               (("calibration", train), ("independent", check))}
    fit = fits["independent_raw"]
    best = fits["matched_shape"]
    counts = (design @ fit + offset).reshape(heldout.shape)
    upper = slice(HIGH * heldout.shape[1], (HIGH + 1) * heldout.shape[1])
    ext_boot = [fit_mixture((heldout + b).ravel(), design, fit, offset)[0][HIGH]
                for b in check["bootstrap_expected"]]
    return dict(status="CONDITIONAL_TEMPLATE_STUDY", setting=signal["setting"], seed=seed,
        luminosity_fb_inv=lumi, calibration_bandwidth_GeV=0.1, w_edges_GeV=signal["w_edges_GeV"],
        inputs_sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                       for p in (BENCHMARK, signal_path, response_path, *calibration, *validation)},
        detector_streams=provenance, response_paper_status=response["paper_status"],
        reference_signal_only_pb=ref.tolist(), generated_truth_reference_pb=(
            np.asarray(response["heldout_truth_expected"]) * response["pb_per_truth_event"]).tolist(),
        exact_counting_window_GeV=response["mass_window_GeV"], exact_window=windows,
        fitted_spectra=results, independent_bandwidth_tests=bandwidth_test,
        matched_counting_toys=joint_toys(design @ best + offset, design, offset, best,
                                         np.random.default_rng(toy_seed), toys),
        independent_chunk_bootstrap=dict(draws=bootstrap, fraction_at_zero=float(np.mean(np.array(ext_boot) < 1e-6)),
            quantiles_16_50_84_pb=np.quantile(ext_boot, [.16, .5, .84]).tolist()),
        plot=dict(mass_edges_GeV=edges, data_expected=external[HIGH].tolist(),
                  fit_total=counts[HIGH].tolist(), fit_bh=(fit[-1] * pdfs[HIGH, :, 3]).tolist(),
                  fit_1s=(design[upper, :5] @ fit[:5] + offset[upper]).tolist(),
                  window_GeV=response["mass_window_GeV"], reference_pb=float(ref[HIGH]),
                  naive_pb=windows["independent"]["all_as_1S_pb"][HIGH], fit_pb=float(fit[HIGH]),
                  profile_interval_pb=results["independent_raw"]["upper_W_interval_pb"],
                  matched_fit_pb=float(best[HIGH]), matched_interval_pb=results["matched_shape"]["upper_W_interval_pb"],
                  luminosity_fb_inv=lumi, w_range_GeV=signal["w_edges_GeV"][-2:]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--signal", type=Path, default=DATA / "w_signal_9x275.json")
    parser.add_argument("--response", type=Path, default=DATA / "w_9x275-hiacc_1s_response.json")
    for name, prefix in (("calibration", "w"), ("validation", "w_validation")):
        parser.add_argument("--" + name, nargs=2, type=Path, default=[
            DATA / f"{prefix}_9x275-hiacc_{h}.json" for h in ("hminus", "hplus")])
    parser.add_argument("--toys", type=int, default=1000)
    parser.add_argument("--bootstrap", type=int, default=300)
    parser.add_argument("--seed", type=int, default=20261211)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = run(args.signal, args.response, args.calibration, args.validation, args.toys, args.bootstrap, args.seed)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
