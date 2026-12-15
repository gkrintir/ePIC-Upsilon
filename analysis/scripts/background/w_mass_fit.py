#!/usr/bin/env python3
"""Fit three independent Υ yields and a free BH yield per reconstructed W bin."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import brentq, minimize
from scipy.special import kl_div

COMPONENTS = ("1S", "2S", "3S", "BH")
DEFAULT_BANDWIDTH_GEV = 0.10


def poisson_deviance(counts, means):
    """Twice the Poisson log-likelihood ratio to the saturated model."""
    return float(2 * np.sum(kl_div(counts, means)))


def fit_mixture(counts, shapes, initial=None, offset=None):
    """Fit nonnegative coefficients for the columns of shapes at fixed offset.

    Columns may be normalized PDFs (yield fits) or response-folded spectra per
    unit cross section. Returns the coefficients and the Poisson deviance.
    """
    n, design = np.asarray(counts, float), np.asarray(shapes, float)
    fixed = np.zeros_like(n) if offset is None else np.asarray(offset, float)
    if (n.ndim != 1 or design.ndim != 2 or design.shape[0] != n.size
            or fixed.shape != n.shape):
        raise ValueError("Incompatible counts, template columns or fixed prediction")
    if any(np.any(~np.isfinite(a) | (a < 0)) for a in (n, design, fixed)):
        raise ValueError("The Poisson model requires finite, nonnegative inputs")
    col_sums = design.sum(axis=0)
    if np.any(col_sums == 0):
        raise ValueError("An empty template leaves a coefficient unidentified")
    if np.any((n > 0) & (design.sum(axis=1) + fixed == 0)):
        raise ValueError("Positive counts outside the support of the templates")
    if not len(col_sums) or not np.any(n):
        return np.zeros_like(col_sums), poisson_deviance(n, fixed)
    if initial is None:
        initial = np.full(len(col_sums), max(n.sum() - fixed.sum(), 1.) / len(col_sums)) / col_sums
    initial = np.asarray(initial, float)
    if initial.shape != col_sums.shape or np.any(~np.isfinite(initial) | (initial < 0)):
        raise ValueError("Invalid initial coefficients")

    # Precondition the convex likelihood using an approximate information
    # diagonal. This also permits mixing cross sections and yield parameters.
    reference = fixed + design @ np.maximum(initial, 1. / col_sums)
    scale = 1. / np.sqrt(np.sum(design**2 / np.maximum(reference[:, None], 1.e-12), axis=0))
    scaled = design * scale
    positive = n > 0

    def objective(x):
        mu = fixed + scaled @ x
        safe = np.maximum(mu[positive], 1.e-40)
        nll = np.sum(kl_div(n[positive], safe)) + np.sum(mu[~positive])
        score = scaled.sum(axis=0) - (n[positive] / safe) @ scaled[positive]
        return float(nll), score

    x0 = initial / scale
    bounds = [(0., None)] * len(scale)
    result = minimize(objective, x0, method="L-BFGS-B", jac=True, bounds=bounds,
                      options={"ftol": 2.e-12, "gtol": 2.e-7, "maxiter": 500,
                               "maxls": 60})
    # Check the projected gradient at the solution. A nominal optimizer
    # success can otherwise conceal a failed line search at an empty component.
    score = result.jac.copy()
    score[(result.x < 1.e-8) & (score > 0)] = 0.
    if not result.success or np.max(np.abs(score)) > 2.e-4:
        result = minimize(objective, np.maximum(result.x, 1.e-6), method="SLSQP",
                          jac=True, bounds=bounds, options={"ftol": 2.e-12, "maxiter": 1000})
        score = result.jac.copy()
        score[(result.x < 1.e-7) & (score > 0)] = 0.
        if not result.success or np.max(np.abs(score)) > 3.e-4:
            raise RuntimeError(f"Poisson mixture minimum failed: {result.message}")
    fit = result.x * scale
    return fit, poisson_deviance(n, fixed + design @ fit)


def profile_deviance(counts, shapes, parameter, value, best, offset=None):
    if value < 0:
        return np.inf
    keep = np.arange(shapes.shape[1]) != parameter
    fixed = value * shapes[:, parameter]
    if offset is not None:
        fixed = fixed + offset
    other = shapes[:, keep]
    if np.any((counts > 0) & (fixed + other.sum(axis=1) == 0)):
        return np.inf
    return fit_mixture(counts, other, best[keep], fixed)[1]


def profile_interval(counts, shapes, parameter, initial=None, offset=None, threshold=1.):
    """Two bounded profile-likelihood crossings, including the physical zero."""
    if not np.isfinite(threshold) or threshold <= 0:
        raise ValueError("The likelihood threshold must be strictly positive")
    counts, shapes = np.asarray(counts, float), np.asarray(shapes, float)
    best, dev = fit_mixture(counts, shapes, initial, offset)
    center = best[parameter]

    def crossing(value):
        return profile_deviance(counts, shapes, parameter, value, best, offset) - dev - threshold

    low = brentq(crossing, 0., center) if center > 0 and crossing(0.) > 0 else 0.
    step = max(1., np.sqrt(counts.sum()) / shapes[:, parameter].sum())
    for _ in range(60):
        if crossing(center + step) >= 0:
            return float(low), float(brentq(crossing, center, center + step))
        step *= 2
    raise RuntimeError("No finite upper profile-likelihood crossing")


def smooth_background(hist, edges, bandwidth_GeV=DEFAULT_BANDWIDTH_GEV):
    """Reflect the histogram at the edges to preserve yield on the fit window."""
    hist, edges = np.asarray(hist, float), np.asarray(edges, float)
    widths = np.diff(edges)
    if (hist.ndim != 2 or widths.shape != (hist.shape[1],) or np.any(widths <= 0)
            or not np.allclose(widths, widths[0]) or not np.isfinite(bandwidth_GeV)
            or bandwidth_GeV < 0 or not np.isfinite(hist).all() or np.any(hist < 0)):
        raise ValueError("Invalid BH mass histogram, edges or smoothing bandwidth")
    if bandwidth_GeV == 0:
        return hist.copy()
    return gaussian_filter1d(hist, bandwidth_GeV / widths[0], axis=1, mode="reflect")


def build_models(signal, background, bandwidth_GeV=DEFAULT_BANDWIDTH_GEV):
    """Build component densities and expected yields for each reconstructed W bin.

    Independent signal training histograms calibrate the three line shapes.
    Held-out simulated events supply the injected signal mass distributions.
    BH has the same smoothed shape in nominal generation and fitting. Its yield
    in each W bin is an unconstrained, nonnegative parameter in all fits.
    """
    expected_shape = (len(signal["w_edges_GeV"]) - 1, len(signal["mass_edges_GeV"]) - 1)
    bh = smooth_background(background, signal["mass_edges_GeV"], bandwidth_GeV)
    train, heldout = [], []
    for state in COMPONENTS[:-1]:
        src = signal["states"][state]
        train.append(np.asarray(src["train"]["mass_expected"], float))
        heldout.append(np.asarray(src["heldout"]["mass_expected"], float))
    if any(a.shape != expected_shape or np.any(a < 0) or not np.isfinite(a).all()
           for a in [*train, *heldout, bh]):
        raise ValueError("Signal and background must share the analysis W and mass binning")
    template = np.stack([*train, bh], axis=-1)
    sums = template.sum(axis=1, keepdims=True)
    if np.any(sums <= 0):
        raise ValueError("At least one component has zero template support in a W bin")
    generation = np.stack([*heldout, bh], axis=-1)
    return template / sums, generation.sum(axis=2), generation.sum(axis=1)


def _fit_rows(means, shapes, start):
    results = [fit_mixture(n, pdfs, yields) for n, pdfs, yields in zip(means, shapes, start)]
    fitted, deviance = zip(*results)
    return np.stack(fitted), np.asarray(deviance)


def run_study(signal, paths, n_toys=1000, n_bootstrap=300, seed=913357,
              bandwidth=DEFAULT_BANDWIDTH_GEV, validation_bh=None):
    """Perform conditional counting fits and separate detector-template checks."""
    from analysis.scripts.background.w_bh import project_benchmark

    if n_toys < 2 or n_bootstrap < 2:
        raise ValueError("Need at least two Poisson toys and two chunk resamples")
    boot_seed, toy_seed = np.random.SeedSequence(seed).spawn(2)
    bh = project_benchmark(paths, luminosity=signal["luminosity_fb_inv"],
                           bootstrap_draws=n_bootstrap, rng=np.random.default_rng(boot_seed))
    raw = np.asarray(bh["expected"])
    w_edges = signal["w_edges_GeV"]
    mass_edges = signal["mass_edges_GeV"]
    if (not np.array_equal(w_edges, bh["w_edges_GeV"])
            or not np.allclose(mass_edges, bh["mass_edges_GeV"], rtol=0, atol=1e-10)):
        raise ValueError("Signal and BH bin edges differ")
    shapes, expected, injected = build_models(signal, raw, bandwidth)
    bh_nominal = smooth_background(raw, mass_edges, bandwidth)
    heldout_signal = expected - bh_nominal
    fitted, deviances = _fit_rows(expected, shapes, injected)
    intervals = [profile_interval(n, m, 0, p) for n, m, p in zip(expected, shapes, fitted)]

    # The unsmoothed weighted pseudo-data retain the finite-simulation
    # fluctuations. Fit the same pseudo-data with each calibration variation.
    def stress(name, generation_bh, calibration_bh, width):
        calibration = build_models(signal, calibration_bh, width)[0]
        y, d = _fit_rows(heldout_signal + generation_bh, calibration, fitted)
        return {"name": name, "bandwidth_GeV": width,
                "fitted_yields": y.tolist(), "deviance": d.tolist(),
                "1S_shift_from_injected": (y[:, 0] - injected[:, 0]).tolist()}

    stresses = [stress("raw all-chunk BH injected", raw, raw, bandwidth)]
    halves = [np.asarray(project_benchmark(paths, luminosity=signal["luminosity_fb_inv"],
                         chunk_parity=i)["expected"]) for i in (0, 1)]
    for i, j in ((0, 1), (1, 0)):
        stresses.append(stress(f"raw parity {i} injected, parity {j} template", halves[i], halves[j], bandwidth))
    for width in (0.05, 0.15):
        stresses.append(stress("nominal BH injected, alternate smoothing", bh_nominal, raw, width))

    independent = None
    if validation_bh is not None:
        from analysis.scripts.background.w_split import check_disjoint_streams

        independent = check_disjoint_streams(paths, validation_bh)
        check = project_benchmark(validation_bh, luminosity=signal["luminosity_fb_inv"])["expected"]
        stresses.append(stress("independent raw BH injected", check, raw, bandwidth))
        stresses.append(stress("independent smoothed BH injected", smooth_background(check, mass_edges, bandwidth),
                               raw, bandwidth))

    # Resample simulation files within helicity so each file's selected
    # weights and its generated denominator share the same multiplicity.
    bootstrap_raw = np.asarray(bh["bootstrap_expected"])
    bootstrap_smoothed = np.stack([smooth_background(x, mass_edges, bandwidth) for x in bootstrap_raw])
    bootstrap_yields = np.stack([_fit_rows(heldout_signal + x, shapes, fitted)[0] for x in bootstrap_smoothed])

    toy_counts = np.random.default_rng(toy_seed).poisson(expected, size=(n_toys, *expected.shape))
    toy_yields = np.empty((n_toys, *injected.shape))
    covered = np.empty((n_toys, len(shapes)), bool)
    for t, counts in enumerate(toy_counts):
        for w, (n, design) in enumerate(zip(counts, shapes)):
            y, dev = fit_mixture(n, design, fitted[w])
            truth_dev = profile_deviance(n, design, 0, injected[w, 0], y)
            toy_yields[t, w] = y
            covered[t, w] = truth_dev - dev <= 1.

    truth_1s = injected[:, 0]
    fitted_1s = toy_yields[:, :, 0]
    coverage = covered.mean(axis=0)
    boot_shifts = bootstrap_yields[:, :, 0] - fitted[:, 0]
    report = {
        "w_edges_GeV": w_edges, "mass_edges_GeV": mass_edges, "components": list(COMPONENTS),
        "model": "Extended binned Poisson fit with nonnegative 1S, 2S, 3S and BH yields free per reco W bin",
        "generation": "Held-out signal histograms plus the smoothed, TFoam-weighted BH benchmark",
        "calibration": "Separate signal training half and independent Gaussian smoothing in each reco W bin",
        "luminosity_fb_inv": signal["luminosity_fb_inv"], "bandwidth_GeV": bandwidth, "seed": seed,
        "injected_yields": injected.tolist(), "asimov_fitted_yields": fitted.tolist(),
        "asimov_deviance": deviances.tolist(), "asimov_1S_profile_interval": intervals,
        "interval_convention": "Single-parameter Poisson deviance rise 1, other three yields reoptimized",
        "template_tests": stresses,
        "bootstrap": {"draws": n_bootstrap, "unit": "RECO chunk within helicity",
                      "1S_yield_shift_quantiles_16_50_84": np.quantile(boot_shifts, [.16, .5, .84], axis=0).tolist(),
                      "1S_yield_shift_sd": np.std(boot_shifts, axis=0, ddof=1).tolist()},
        "counting_toys": {"draws": n_toys, "truth_1S": truth_1s.tolist(),
                          "1S_mean_bias": (fitted_1s.mean(axis=0) - truth_1s).tolist(),
                          "1S_sd": fitted_1s.std(axis=0, ddof=1).tolist(),
                          "1S_quantiles_16_50_84": np.quantile(fitted_1s, [.16, .5, .84], axis=0).tolist(),
                          "1S_zero_boundary_fraction": np.mean(fitted_1s < 1.e-6, axis=0).tolist(),
                          "1S_delta1_coverage": coverage.tolist(),
                          "coverage_mc_se": np.sqrt(coverage * (1. - coverage) / n_toys).tolist()},
    }
    if independent is not None:
        report["detector_streams"] = independent
    arrays = {"toy_counts": toy_counts, "toy_yields": toy_yields, "bootstrap_yields": bootstrap_yields,
              "bootstrap_bh_smoothed": bootstrap_smoothed}
    return report, arrays


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--signal", type=Path, required=True)
    parser.add_argument("--bh", type=Path, nargs=2, required=True, metavar=("HMINUS", "HPLUS"))
    parser.add_argument("--validation-bh", type=Path, nargs=2, metavar=("HMINUS", "HPLUS"))
    parser.add_argument("--bandwidth", type=float, default=DEFAULT_BANDWIDTH_GEV)
    parser.add_argument("--toys", type=int, default=1000)
    parser.add_argument("--bootstrap", type=int, default=300)
    parser.add_argument("--seed", type=int, default=913357)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--samples", type=Path, help="Optional NumPy archive containing simulated toy outcomes")
    args = parser.parse_args()
    signal = json.loads(args.signal.read_text())
    result, arrays = run_study(signal, args.bh, args.toys, args.bootstrap, args.seed, args.bandwidth,
                               args.validation_bh)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    if args.samples is not None:
        args.samples.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(args.samples, **arrays)


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
    main()
