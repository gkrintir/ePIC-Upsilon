#!/usr/bin/env python3
"""Simultaneous three-state Upsilon + Bethe–Heitler continuum mass fit and profile intervals.

Supports three continuum parameterizations on the 8–12 GeV mass spectrum:
  - ``exp_quadratic``: N_bkg * exp(b1 * u + b2 * (u^2 - 1/3)) integrated per bin,
    where u = (m - 10 GeV) / 2 GeV in [-1, 1] (primary data-like smooth continuum).
  - ``exp_linear``: N_bkg * exp(b1 * u) integrated per bin (single-slope check).
  - ``mc_template``: N_bkg * p_BH_MC (floating-yield exact MC shape cross-check).

Signal yields N_1S, N_2S, N_3S and N_bkg are parameterized directly as nonnegative
expected counts (N >= 0) so low-significance states near N = 0 retain well-conditioned
Jacobians and exact physical boundary handling at zero signal.
"""
from __future__ import annotations

import copy
import math
from typing import Any

import numpy as np
from scipy.optimize import brentq, least_squares
from scipy.stats import chi2

import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
if str(REPO / "plotting") not in sys.path:
    sys.path.insert(0, str(REPO / "plotting"))

from upsilon_esr.reconstruction import MASSES, SHAPE_NAMES, mass_probabilities, poisson_residual

STATES = ("1S", "2S", "3S")
BACKGROUND_MODELS = ("exp_quadratic", "exp_linear", "mc_template")
# 5-point Gauss–Legendre nodes and weights on [0, 1] for exact bin integration.
_GL_NODES_01 = 0.5 * (np.polynomial.legendre.leggauss(5)[0] + 1.0)
_GL_WEIGHTS_01 = 0.5 * np.polynomial.legendre.leggauss(5)[1]


def deviance(observed: np.ndarray, model: np.ndarray) -> float:
    return float(np.sum(poisson_residual(observed, model) ** 2))


def continuum_probabilities(
    edges: np.ndarray,
    kind: str,
    shape_params: np.ndarray,
    mc_template_prob: np.ndarray | None = None,
) -> np.ndarray:
    """Normalized per-bin background probabilities across ``edges``."""
    edges = np.asarray(edges, dtype=float)
    if kind == "mc_template":
        if mc_template_prob is None:
            raise ValueError("mc_template background model requires mc_template_prob")
        prob = np.maximum(np.asarray(mc_template_prob, dtype=float), 1e-16)
        return prob / prob.sum()

    lo, hi = edges[:-1], edges[1:]
    widths = hi - lo
    # Quadrature points inside each bin: shape (n_bins, 5)
    m_quad = lo[:, None] + widths[:, None] * _GL_NODES_01[None, :]
    center = 0.5 * (edges[0] + edges[-1])
    halfspan = 0.5 * (edges[-1] - edges[0])
    u = (m_quad - center) / halfspan

    b1 = float(shape_params[0])
    b2 = float(shape_params[1]) if kind == "exp_quadratic" else 0.0
    exponent = b1 * u + b2 * (u * u - 1.0 / 3.0)
    exponent -= float(np.max(exponent))
    integrals = widths * (np.exp(exponent) @ _GL_WEIGHTS_01)
    prob = np.maximum(integrals, 1e-16)
    return prob / prob.sum()


def _fit_continuum_seed(
    edges: np.ndarray,
    bh_counts: np.ndarray,
    kind: str,
    bh_mc_variance: np.ndarray | None = None,
) -> np.ndarray:
    """Fit smooth exponential shape parameters to the BH histogram alone for initialization."""
    if kind == "mc_template":
        return np.zeros(0, dtype=float)
    total = float(np.sum(bh_counts))
    n_par = 2 if kind == "exp_quadratic" else 1
    if total <= 0:
        return np.zeros(n_par, dtype=float)
    p0 = np.zeros(n_par, dtype=float)
    lo = np.full(n_par, -10.0)
    hi = np.full(n_par, 10.0)
    if bh_mc_variance is not None:
        v_mc = np.maximum(np.asarray(bh_mc_variance, dtype=float), 0.0)
        med = max(float(np.median(bh_counts)), 1.0)
        w = np.sqrt(med / (med + v_mc))
    else:
        w = np.ones_like(bh_counts, dtype=float)
    res = least_squares(
        lambda p: w * poisson_residual(
            bh_counts, total * continuum_probabilities(edges, kind, p)
        ),
        p0,
        bounds=(lo, hi),
        x_scale="jac",
        ftol=1e-10,
        xtol=1e-10,
        gtol=1e-9,
    )
    return res.x


class JointMassBHModel:
    """Parametric 3-DSCB + continuum Poisson deviance model with nuisance profiling."""

    def __init__(
        self,
        edges: np.ndarray,
        observed: np.ndarray,
        calibrations: dict[str, Any],
        background_model: str = "exp_quadratic",
        mc_bh_template: np.ndarray | None = None,
        float_common_shape: bool = True,
        signal_seed: dict[str, float] | None = None,
        bh_seed: float | None = None,
        bh_mc_variance: np.ndarray | None = None,
        bin_weights: np.ndarray | None = None,
    ):
        if background_model not in BACKGROUND_MODELS:
            raise ValueError(f"Unsupported background_model: {background_model}")
        self.edges = np.asarray(edges, dtype=float)
        self.observed = np.asarray(observed, dtype=float)
        if self.edges.ndim != 1 or len(self.edges) < 5 or np.any(np.diff(self.edges) <= 0):
            raise ValueError("Invalid mass edges")
        if self.observed.shape != (len(self.edges) - 1,) or np.any(self.observed < 0):
            raise ValueError("Invalid observed/Asimov mass histogram")

        if bin_weights is None:
            self.bin_weights = np.ones_like(self.observed, dtype=float)
        else:
            bw = np.asarray(bin_weights, dtype=float)
            if bw.shape != self.observed.shape or np.any(~np.isfinite(bw)) or np.any(bw <= 0):
                raise ValueError("Invalid bin_weights")
            self.bin_weights = bw

        self.background_model = background_model
        self.float_common_shape = bool(float_common_shape)
        self.shapes = {}
        for s in STATES:
            if not calibrations[s].get("converged", False):
                raise ValueError(f"{s}: upstream DSCB calibration did not converge")
            self.shapes[s] = np.array(
                [calibrations[s]["parameters"][n]["value"] for n in SHAPE_NAMES], dtype=float
            )
            mass_probabilities(self.edges, self.shapes[s])

        self.mc_prob = None
        if mc_bh_template is not None:
            mc_arr = np.asarray(mc_bh_template, dtype=float)
            if mc_arr.shape != self.observed.shape or np.any(mc_arr < 0):
                raise ValueError("Invalid mc_bh_template histogram")
            if mc_arr.sum() > 0:
                self.mc_prob = np.maximum(mc_arr, 1e-16) / mc_arr.sum()
            else:
                self.mc_prob = np.full_like(mc_arr, 1.0 / len(mc_arr))
        elif background_model == "mc_template":
            raise ValueError("mc_template requires mc_bh_template")

        # Parameter layout:
        #   0: N_1S, 1: N_2S, 2: N_3S,
        #   3: common_mass_offset_GeV, 4: log_common_width_scale,
        #   5: N_bkg,
        #   6: bkg_b1 (if exp_linear or exp_quadratic),
        #   7: bkg_b2 (if exp_quadratic)
        names = [
            "yield_1S",
            "yield_2S",
            "yield_3S",
            "common_mass_offset_GeV",
            "log_common_width_scale",
            "yield_bkg",
        ]
        if background_model in ("exp_linear", "exp_quadratic"):
            names.append("bkg_exp_slope")
        if background_model == "exp_quadratic":
            names.append("bkg_exp_curvature")
        self.param_names = tuple(names)

        obs_total = max(float(self.observed.sum()), 1.0)
        s_init = [
            float(signal_seed[s]) if signal_seed and s in signal_seed else 0.05 * obs_total
            for s in STATES
        ]
        offsets = [self.shapes[s][0] - MASSES[s] for s in STATES]
        w_off = [max(v, 1e-3) for v in s_init]
        offset0 = float(np.clip(np.average(offsets, weights=w_off), -0.035, 0.035))
        b_init = float(bh_seed) if bh_seed is not None else max(obs_total - sum(s_init), 1.0)
        b_shape_init = (
            _fit_continuum_seed(self.edges, mc_bh_template, background_model, bh_mc_variance)
            if mc_bh_template is not None
            else np.zeros(len(names) - 6, dtype=float)
        )

        self.initial = np.r_[s_init, offset0, 0.0, b_init, b_shape_init]
        y_max = max(10.0 * obs_total, 500.0)
        lower = [0.0, 0.0, 0.0, -0.04, math.log(0.70), 0.0] + [-10.0] * len(b_shape_init)
        upper = [y_max, y_max, y_max, 0.04, math.log(1.40), y_max] + [10.0] * len(b_shape_init)
        self.lower = np.asarray(lower, dtype=float)
        self.upper = np.asarray(upper, dtype=float)
        self.initial = np.clip(self.initial, self.lower, self.upper)

        active = [0, 1, 2]
        if self.float_common_shape:
            active += [3, 4]
        active += list(range(5, len(names)))
        self.active = np.asarray(active, dtype=int)

    def components(self, full: np.ndarray) -> dict[str, np.ndarray]:
        out = {}
        width_scale = math.exp(float(full[4]))
        for j, s in enumerate(STATES):
            shape = self.shapes[s].copy()
            shape[0] = MASSES[s] + float(full[3])
            shape[1] *= width_scale
            out[s] = float(full[j]) * mass_probabilities(self.edges, shape)
        out["background"] = float(full[5]) * continuum_probabilities(
            self.edges, self.background_model, full[6:], self.mc_prob
        )
        return out

    def predict(self, full: np.ndarray) -> np.ndarray:
        comp = self.components(full)
        return comp["1S"] + comp["2S"] + comp["3S"] + comp["background"]

    def weighted_deviance(self, full: np.ndarray) -> float:
        r = self.bin_weights * poisson_residual(self.observed, self.predict(full))
        return float(np.sum(r * r))

    def solve(
        self,
        fixed_index: int | None = None,
        fixed_value: float | None = None,
        extra_seeds: list[np.ndarray] | None = None,
        warm_fast: bool = False,
    ) -> tuple[float, np.ndarray, bool]:
        free = [int(i) for i in self.active if i != fixed_index]
        primary_seed = (extra_seeds[0].copy() if extra_seeds else self.initial.copy())
        seeds = [primary_seed]
        if not warm_fast:
            if extra_seeds:
                seeds.append(self.initial.copy())
            perturbed = self.initial.copy()
            for i in free:
                if i in (0, 1, 2, 5):
                    perturbed[i] = np.clip(max(perturbed[i] * 1.07, 1.0), self.lower[i], self.upper[i])
                elif i == 3:
                    perturbed[i] = np.clip(perturbed[i] + 0.005, self.lower[i], self.upper[i])
                elif i == 4:
                    perturbed[i] = np.clip(perturbed[i] - 0.06, self.lower[i], self.upper[i])
                else:
                    perturbed[i] = np.clip(perturbed[i] - 0.15, self.lower[i], self.upper[i])
            seeds.append(perturbed)

        tol = 1e-8 if warm_fast else 1e-10
        best_dev = float("inf")
        best_full = None
        any_ok = False
        bw = self.bin_weights
        idx_s = 0
        while idx_s < len(seeds):
            seed = seeds[idx_s]
            idx_s += 1
            if fixed_index is not None:
                seed[fixed_index] = float(fixed_value)
            seed = np.clip(seed, self.lower, self.upper)

            def expand(p, base=seed):
                full = base.copy()
                full[free] = p
                return full

            try:
                res = least_squares(
                    lambda p: bw * poisson_residual(self.observed, self.predict(expand(p))),
                    seed[free],
                    bounds=(self.lower[free], self.upper[free]),
                    x_scale="jac",
                    ftol=tol,
                    xtol=tol,
                    gtol=tol,
                    max_nfev=3000 if warm_fast else 5000,
                )
                full = expand(res.x)
                dev = self.weighted_deviance(full)
                if np.isfinite(dev) and np.all(np.isfinite(full)):
                    any_ok = any_ok or bool(res.success)
                    if dev < best_dev:
                        best_dev = dev
                        best_full = full
            except (ValueError, FloatingPointError, RuntimeError):
                pass
            if warm_fast and not any_ok and len(seeds) == 1:
                fallback = self.initial.copy()
                for i in free:
                    if i in (0, 1, 2, 5):
                        fallback[i] = np.clip(max(fallback[i] * 1.07, 1.0), self.lower[i], self.upper[i])
                seeds.append(fallback)

        if best_full is None:
            raise RuntimeError("Joint Signal+BH mass optimization failed from all starts")
        return best_dev, best_full, any_ok


def _format_interval(
    value: float,
    low: float | None,
    high: float | None,
    low_status: str,
    high_status: str,
) -> dict[str, Any]:
    two_sided = low_status == "CROSSING" and high_status == "CROSSING"
    zero_bounded = low_status == "LOWER_AT_ZERO" and high_status == "CROSSING"
    if two_sided:
        status = "TWO_SIDED"
    elif zero_bounded:
        status = "LOWER_AT_ZERO"
    else:
        status = ";".join(
            f"{d}_{f}"
            for d, f in (("LOWER", low_status), ("UPPER", high_status))
            if f != "CROSSING"
        )
    has_bounds = low is not None and high is not None and (two_sided or zero_bounded)
    return {
        "value": float(value),
        "lower": None if low is None else float(low),
        "upper": None if high is None else float(high),
        "error_low": float(value - low) if has_bounds else None,
        "error_high": float(high - value) if has_bounds else None,
        "status": status,
    }


def fit_and_profile_mass_bh(
    edges: np.ndarray,
    signal_means: dict[str, np.ndarray],
    calibrations: dict[str, Any],
    bh_expected: np.ndarray,
    *,
    luminosity_invfb: float,
    background_model: str = "exp_quadratic",
    float_common_shape: bool = True,
    coverage: float = 0.6826894921370859,
    profile_intervals: bool = True,
    bh_mc_variance: np.ndarray | None = None,
) -> dict[str, Any]:
    """Fit 3 DSCB peaks + continuum to Signal+BH Asimov spectrum and profile intervals."""
    edges = np.asarray(edges, dtype=float)
    bh_expected = np.asarray(bh_expected, dtype=float)
    sig_totals = {s: float(np.sum(signal_means[s])) for s in STATES}
    asimov = sum((np.asarray(signal_means[s], dtype=float) for s in STATES)) + bh_expected

    bin_weights = None
    if bh_mc_variance is not None and background_model != "mc_template":
        v_mc = np.maximum(np.asarray(bh_mc_variance, dtype=float), 0.0)
        pilot_model = JointMassBHModel(
            edges,
            asimov,
            calibrations,
            background_model=background_model,
            mc_bh_template=bh_expected,
            float_common_shape=float_common_shape,
            signal_seed=sig_totals,
            bh_seed=float(bh_expected.sum()),
            bh_mc_variance=v_mc,
        )
        mu0 = np.maximum(pilot_model.predict(pilot_model.initial), 1e-9)
        pilot_model.bin_weights = np.sqrt(mu0 / (mu0 + v_mc))
        _, p_step1, _ = pilot_model.solve()
        mu1 = np.maximum(pilot_model.predict(p_step1), 1e-9)
        bin_weights = np.sqrt(mu1 / (mu1 + v_mc))

    model = JointMassBHModel(
        edges,
        asimov,
        calibrations,
        background_model=background_model,
        mc_bh_template=bh_expected,
        float_common_shape=float_common_shape,
        signal_seed=sig_totals,
        bh_seed=float(bh_expected.sum()),
        bh_mc_variance=bh_mc_variance,
        bin_weights=bin_weights,
    )
    min_dev, nominal, converged = model.solve()
    model.initial = nominal.copy()
    comp = model.components(nominal)
    total_fit = model.predict(nominal)

    # Check interior parameter bounds (excluding physical N=0 yield boundary unless hit)
    on_bound = False
    for idx in model.active:
        if idx in (0, 1, 2, 5):
            if np.isclose(nominal[idx], model.upper[idx], rtol=1e-4, atol=1e-5):
                on_bound = True
        else:
            if np.isclose(nominal[idx], model.lower[idx], atol=1e-5) or np.isclose(
                nominal[idx], model.upper[idx], atol=1e-5
            ):
                on_bound = True

    threshold = float(chi2.ppf(coverage, 1))
    cache: dict[tuple[int, float], tuple[float, np.ndarray]] = {}

    def profile_at(index: int, val: float) -> float:
        key = (index, float(val))
        if key not in cache:
            nearby = [
                (abs(x - val), p) for (j, x), (_, p) in cache.items() if j == index
            ]
            extra = [min(nearby, key=lambda t: t[0])[1]] if nearby else None
            dev, full, ok = model.solve(
                fixed_index=index, fixed_value=val, extra_seeds=extra, warm_fast=True
            )
            if not ok:
                dev, full, _ = model.solve(
                    fixed_index=index, fixed_value=val, extra_seeds=extra, warm_fast=False
                )
            if dev < min_dev - max(1e-4, 1e-5 * max(1.0, min_dev)):
                raise RuntimeError(
                    f"Profiling parameter {model.param_names[index]} found lower deviance "
                    f"{dev:.8f} < {min_dev:.8f}"
                )
            cache[key] = (dev, full)
        return cache[key][0]

    def scan_endpoints(index: int, is_yield: bool) -> list[tuple[float | None, str]]:
        nom = float(nominal[index])
        bounds_out: list[tuple[float | None, str]] = []
        for sign, boundary in ((-1.0, float(model.lower[index])), (1.0, float(model.upper[index]))):
            if is_yield and sign < 0:
                if nom <= 1e-8:
                    bounds_out.append((0.0, "LOWER_AT_ZERO"))
                    continue
                d_zero = profile_at(index, 0.0) - min_dev - threshold
                if d_zero <= 0.0:
                    bounds_out.append((0.0, "LOWER_AT_ZERO"))
                    continue
                root = brentq(
                    lambda x: profile_at(index, x) - min_dev - threshold,
                    0.0,
                    nom,
                    xtol=1e-4 * max(1.0, nom),
                    rtol=1e-5,
                    maxiter=80,
                )
                bounds_out.append((float(root), "CROSSING"))
                continue

            if abs(nom - boundary) < 1e-7:
                bounds_out.append((None, "BOUND_REACHED"))
                continue
            step = max(0.12 * nom, 1.5) if is_yield else (0.002 if index == 3 else 0.03)
            prev = nom
            found = False
            while True:
                trial = float(np.clip(nom + sign * step, model.lower[index], model.upper[index]))
                delta = profile_at(index, trial) - min_dev - threshold
                if delta >= 0.0:
                    left, right = sorted((prev, trial))
                    root = brentq(
                        lambda x: profile_at(index, x) - min_dev - threshold,
                        left,
                        right,
                        xtol=1e-4 * max(1.0, abs(nom)) if is_yield else 1e-5,
                        rtol=1e-5,
                        maxiter=80,
                    )
                    bounds_out.append((float(root), "CROSSING"))
                    found = True
                    break
                if trial == boundary:
                    break
                prev = trial
                step *= 1.8
            if not found:
                bounds_out.append((None, "BOUND_REACHED"))
        return bounds_out

    summary_states = {}
    for j, s in enumerate(STATES):
        w_scale = math.exp(float(nominal[4]))
        summary_states[s] = {
            "expected_selected_yield": sig_totals[s],
            "fitted_yield": float(nominal[j]),
            "asimov_yield_bias": float(nominal[j] - sig_totals[s]),
            "asimov_relative_bias": float((nominal[j] - sig_totals[s]) / sig_totals[s])
            if sig_totals[s] > 0
            else None,
            "fitted_mean_GeV": float(MASSES[s] + nominal[3]),
            "fitted_sigma_core_GeV": float(model.shapes[s][1] * w_scale),
            "upstream_shape_mismatch_flag": bool(calibrations[s].get("shape_mismatch_flag", False)),
        }

    bkg_params = {"expected_bh_yield": float(bh_expected.sum()), "fitted_yield": float(nominal[5])}
    if background_model in ("exp_linear", "exp_quadratic"):
        bkg_params["exp_slope_u"] = float(nominal[6])
    if background_model == "exp_quadratic":
        bkg_params["exp_curvature_u2"] = float(nominal[7])

    fit_summary = {
        "converged": bool(converged),
        "background_model": background_model,
        "target_luminosity_invfb": float(luminosity_invfb),
        "fit_interval_GeV": [float(edges[0]), float(edges[-1])],
        "poisson_deviance": float(min_dev),
        "nominal_ndof": int(len(asimov) - len(model.active)),
        "floating_parameter_order": [model.param_names[i] for i in model.active],
        "common_shape_floating": bool(float_common_shape),
        "common_mass_offset_GeV": float(nominal[3]),
        "common_width_scale": float(math.exp(nominal[4])),
        "at_parameter_bound": bool(on_bound),
        "states": summary_states,
        "background": bkg_params,
    }

    intervals_out = None
    if profile_intervals:
        state_intervals: dict[str, Any] = {}
        for j, s in enumerate(STATES):
            ep = scan_endpoints(j, is_yield=True)
            state_intervals[s] = {
                "fitted_yield": _format_interval(
                    float(nominal[j]), ep[0][0], ep[1][0], ep[0][1], ep[1][1]
                )
            }
        bkg_ep = scan_endpoints(5, is_yield=True)
        bkg_interval = _format_interval(
            float(nominal[5]), bkg_ep[0][0], bkg_ep[1][0], bkg_ep[0][1], bkg_ep[1][1]
        )
        if 4 in model.active:
            w_ep = scan_endpoints(4, is_yield=False)
            w_vals = [None if x is None else math.exp(x) for x, _ in w_ep]
            width_int = _format_interval(
                math.exp(float(nominal[4])), w_vals[0], w_vals[1], w_ep[0][1], w_ep[1][1]
            )
        else:
            width_int = {
                "value": float(math.exp(nominal[4])),
                "lower": None,
                "upper": None,
                "error_low": None,
                "error_high": None,
                "status": "FIXED_PARAMETER",
            }
        for s in STATES:
            res = copy.deepcopy(width_int)
            factor = float(model.shapes[s][1] * 1000.0)
            for k in ("value", "lower", "upper", "error_low", "error_high"):
                if res[k] is not None:
                    res[k] *= factor
            res["value"] = float(summary_states[s]["fitted_sigma_core_GeV"] * 1000.0)
            if res["status"] == "TWO_SIDED":
                res["error_low"] = res["value"] - res["lower"]
                res["error_high"] = res["upper"] - res["value"]
            state_intervals[s]["fitted_sigma_core_MeV"] = res

        intervals_out = {
            "method": "conditional_asymptotic_profile_likelihood_with_continuum",
            "background_model": background_model,
            "target_luminosity_invfb": float(luminosity_invfb),
            "nominal_coverage": float(coverage),
            "delta_poisson_deviance_threshold": threshold,
            "states": state_intervals,
            "background_yield": bkg_interval,
            "common_width_scale": width_int,
            "diagnostics": {
                "nominal_deviance": float(min_dev),
                "profile_grid_evaluations": len(cache),
            },
        }

    return {
        "edges_GeV": edges.tolist(),
        "asimov_total": asimov.tolist(),
        "expected_bh": bh_expected.tolist(),
        "expected_signal": {s: np.asarray(signal_means[s], dtype=float).tolist() for s in STATES},
        "fitted_components": {k: v.tolist() for k, v in comp.items()},
        "fitted_total": total_fit.tolist(),
        "nominal_parameters": {name: float(val) for name, val in zip(model.param_names, nominal)},
        "fit_summary": fit_summary,
        "intervals": intervals_out,
    }


def run_mass_fit_toys(
    edges: np.ndarray,
    signal_means: dict[str, np.ndarray],
    calibrations: dict[str, Any],
    bh_expected: np.ndarray,
    *,
    background_model: str = "exp_quadratic",
    float_common_shape: bool = True,
    n_toys: int = 400,
    seed: int = 20261211,
    coverage: float = 0.6826894921370859,
) -> dict[str, Any]:
    """Validate finite-count yield bias, sampling SD, and profile coverage via Poisson toys."""
    edges = np.asarray(edges, dtype=float)
    bh_expected = np.asarray(bh_expected, dtype=float)
    true_sig = {s: float(np.sum(signal_means[s])) for s in STATES}
    asimov = sum((np.asarray(signal_means[s], dtype=float) for s in STATES)) + bh_expected
    threshold = float(chi2.ppf(coverage, 1))

    base = JointMassBHModel(
        edges,
        asimov,
        calibrations,
        background_model=background_model,
        mc_bh_template=bh_expected,
        float_common_shape=float_common_shape,
        signal_seed=true_sig,
        bh_seed=float(bh_expected.sum()),
    )
    _, nom_params, _ = base.solve()

    rng = np.random.default_rng(seed)
    draws = rng.poisson(asimov, size=(n_toys, len(asimov)))
    yields = {s: [] for s in STATES}
    covered = {s: 0 for s in STATES}
    zero_hits = {s: 0 for s in STATES}
    failures = 0

    for counts in draws:
        toy_model = JointMassBHModel(
            edges,
            counts.astype(float),
            calibrations,
            background_model=background_model,
            mc_bh_template=bh_expected,
            float_common_shape=float_common_shape,
            signal_seed=true_sig,
            bh_seed=float(bh_expected.sum()),
        )
        toy_model.initial = np.clip(nom_params.copy(), toy_model.lower, toy_model.upper)
        try:
            d_min, best, _ = toy_model.solve(warm_fast=True)
            toy_model.initial = best.copy()
            prof_devs = []
            for j, s in enumerate(STATES):
                d_true, _, _ = toy_model.solve(fixed_index=j, fixed_value=true_sig[s], warm_fast=True)
                prof_devs.append(max(0.0, d_true - d_min))
            for j, s in enumerate(STATES):
                yields[s].append(float(best[j]))
                if best[j] <= 1e-6:
                    zero_hits[s] += 1
                if prof_devs[j] <= threshold:
                    covered[s] += 1
        except RuntimeError:
            failures += 1

    n_ok = n_toys - failures
    out_states = {}
    for s in STATES:
        arr = np.asarray(yields[s], dtype=float)
        cov = covered[s] / n_toys if n_toys > 0 else 0.0
        sd = float(np.std(arr, ddof=1)) if len(arr) > 1 else 0.0
        bias = float(np.mean(arr) - true_sig[s]) if len(arr) else None
        out_states[s] = {
            "true_yield": true_sig[s],
            "toy_mean": float(np.mean(arr)) if len(arr) else None,
            "toy_median": float(np.median(arr)) if len(arr) else None,
            "sampling_sd": sd,
            "bias": bias,
            "bias_over_sd": float(bias / sd) if (bias is not None and sd > 0) else None,
            "quantiles_16_50_84": np.quantile(arr, [0.1586552539, 0.5, 0.8413447461]).tolist()
            if len(arr)
            else None,
            "profile_coverage": cov,
            "profile_coverage_se": math.sqrt(cov * (1.0 - cov) / n_toys) if n_toys > 0 else None,
            "zero_boundary_fraction": float(zero_hits[s] / n_ok) if n_ok > 0 else None,
        }
    return {
        "n_toys": n_toys,
        "successful_toys": n_ok,
        "failed_fraction": float(failures / n_toys) if n_toys > 0 else 0.0,
        "background_model": background_model,
        "nominal_coverage": float(coverage),
        "states": out_states,
    }
