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
BACKGROUND_MODELS = ("exp_quadratic", "exp_linear", "exp_cubic", "mc_template")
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
    b2 = float(shape_params[1]) if kind in ("exp_quadratic", "exp_cubic") else 0.0
    b3 = float(shape_params[2]) if kind == "exp_cubic" else 0.0
    exponent = b1 * u + b2 * (u * u - 1.0 / 3.0) + b3 * (u * u * u - 0.6 * u)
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
    n_par = 3 if kind == "exp_cubic" else (2 if kind == "exp_quadratic" else 1)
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
        if background_model in ("exp_linear", "exp_quadratic", "exp_cubic"):
            names.append("bkg_exp_slope")
        if background_model in ("exp_quadratic", "exp_cubic"):
            names.append("bkg_exp_curvature")
        if background_model == "exp_cubic":
            names.append("bkg_exp_cubic")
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

        lo_e, hi_e = self.edges[:-1], self.edges[1:]
        self._widths = hi_e - lo_e
        m_quad = lo_e[:, None] + self._widths[:, None] * _GL_NODES_01[None, :]
        center = 0.5 * (self.edges[0] + self.edges[-1])
        halfspan = 0.5 * (self.edges[-1] - self.edges[0])
        self._u_quad = (m_quad - center) / halfspan
        self._u2_quad = self._u_quad * self._u_quad - 1.0 / 3.0
        self._u3_quad = self._u_quad * self._u_quad * self._u_quad - 0.6 * self._u_quad
        self._sig_cache: tuple[tuple[float, float], tuple[np.ndarray, np.ndarray, np.ndarray]] | None = None
        self._bkg_cache: tuple[tuple[float, ...], np.ndarray, tuple[np.ndarray, ...]] | None = None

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

    def set_observed(self, observed: np.ndarray) -> None:
        obs = np.asarray(observed, dtype=float)
        if obs.shape != self.observed.shape or np.any(obs < 0):
            raise ValueError("Invalid observed histogram in set_observed")
        self.observed = obs
        y_max = max(10.0 * max(float(obs.sum()), 1.0), 500.0)
        self.upper[0] = y_max
        self.upper[1] = y_max
        self.upper[2] = y_max
        self.upper[5] = y_max

    def _signal_probs(self, dm: float, lws: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        sig_key = (float(dm), float(lws))
        if self._sig_cache is not None and self._sig_cache[0] == sig_key:
            return self._sig_cache[1]
        width_scale = math.exp(sig_key[1])
        probs = []
        for s in STATES:
            shape = self.shapes[s].copy()
            shape[0] = MASSES[s] + sig_key[0]
            shape[1] *= width_scale
            probs.append(mass_probabilities(self.edges, shape))
        res = (probs[0], probs[1], probs[2])
        self._sig_cache = (sig_key, res)
        return res

    def _bkg_prob_and_derivs(self, shape_params: np.ndarray) -> tuple[np.ndarray, tuple[np.ndarray, ...]]:
        if self.background_model == "mc_template":
            assert self.mc_prob is not None
            return self.mc_prob, ()
        b1 = float(shape_params[0])
        b2 = float(shape_params[1]) if self.background_model in ("exp_quadratic", "exp_cubic") else 0.0
        b3 = float(shape_params[2]) if self.background_model == "exp_cubic" else 0.0
        if self.background_model == "exp_cubic":
            key: tuple[float, ...] = (b1, b2, b3)
        elif self.background_model == "exp_quadratic":
            key = (b1, b2)
        else:
            key = (b1,)
        if self._bkg_cache is not None and self._bkg_cache[0] == key:
            return self._bkg_cache[1], self._bkg_cache[2]
        exponent = b1 * self._u_quad
        if self.background_model in ("exp_quadratic", "exp_cubic"):
            exponent = exponent + b2 * self._u2_quad
        if self.background_model == "exp_cubic":
            exponent = exponent + b3 * self._u3_quad
        exponent -= float(np.max(exponent))
        w_exp = np.exp(exponent) * _GL_WEIGHTS_01[None, :]
        raw = self._widths * np.sum(w_exp, axis=1)
        floored = raw >= 1e-16
        integrals = np.where(floored, raw, 1e-16)
        tot = float(integrals.sum())
        pb = integrals / tot
        iu1 = np.where(floored, self._widths * np.sum(w_exp * self._u_quad, axis=1), 0.0) / tot
        dp_db1 = iu1 - pb * float(iu1.sum())
        if self.background_model == "exp_cubic":
            iu2 = np.where(floored, self._widths * np.sum(w_exp * self._u2_quad, axis=1), 0.0) / tot
            dp_db2 = iu2 - pb * float(iu2.sum())
            iu3 = np.where(floored, self._widths * np.sum(w_exp * self._u3_quad, axis=1), 0.0) / tot
            dp_db3 = iu3 - pb * float(iu3.sum())
            derivs: tuple[np.ndarray, ...] = (dp_db1, dp_db2, dp_db3)
        elif self.background_model == "exp_quadratic":
            iu2 = np.where(floored, self._widths * np.sum(w_exp * self._u2_quad, axis=1), 0.0) / tot
            dp_db2 = iu2 - pb * float(iu2.sum())
            derivs = (dp_db1, dp_db2)
        else:
            derivs = (dp_db1,)
        self._bkg_cache = (key, pb, derivs)
        return pb, derivs

    def components(self, full: np.ndarray) -> dict[str, np.ndarray]:
        p1, p2, p3 = self._signal_probs(float(full[3]), float(full[4]))
        pb, _ = self._bkg_prob_and_derivs(full[6:])
        return {
            "1S": float(full[0]) * p1,
            "2S": float(full[1]) * p2,
            "3S": float(full[2]) * p3,
            "background": float(full[5]) * pb,
        }

    def predict(self, full: np.ndarray) -> np.ndarray:
        p1, p2, p3 = self._signal_probs(float(full[3]), float(full[4]))
        pb, _ = self._bkg_prob_and_derivs(full[6:])
        return (
            float(full[0]) * p1
            + float(full[1]) * p2
            + float(full[2]) * p3
            + float(full[5]) * pb
        )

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
        y = self.observed
        zero_y = y <= 0
        nz = ~zero_y
        yn = y[nz]
        bwn = bw[nz]
        bwz = bw[zero_y]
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

            def fun(p):
                return bw * poisson_residual(y, self.predict(expand(p)))

            def jac(p):
                full = expand(p)
                p1, p2, p3 = self._signal_probs(float(full[3]), float(full[4]))
                pb, bderivs = self._bkg_prob_and_derivs(full[6:])
                raw_mu = (
                    float(full[0]) * p1
                    + float(full[1]) * p2
                    + float(full[2]) * p3
                    + float(full[5]) * pb
                )
                mu = np.maximum(raw_mu, 1e-14)
                r = poisson_residual(y, mu)
                dr = np.empty_like(mu)
                dr[zero_y] = -bwz / np.sqrt(2.0 * mu[zero_y])
                mun = mu[nz]
                rn = r[nz]
                near = np.abs(rn) < 1e-6
                tmp = np.empty_like(yn)
                far = ~near
                tmp[far] = -bwn[far] * (yn[far] - mun[far]) / (mun[far] * rn[far])
                if np.any(near):
                    d = (mun[near] - yn[near]) / yn[near]
                    tmp[near] = (
                        -bwn[near]
                        / np.sqrt(yn[near])
                        * (1.0 - (2.0 / 3.0) * d + (7.0 / 12.0) * d * d)
                    )
                dr[nz] = tmp
                dr = np.where(raw_mu > 1e-14, dr, 0.0)
                jmat = np.empty((len(mu), len(free)), dtype=float)
                eps_s = 1e-7
                for col, fi in enumerate(free):
                    if fi == 0:
                        dmu = p1
                    elif fi == 1:
                        dmu = p2
                    elif fi == 2:
                        dmu = p3
                    elif fi == 3:
                        h = eps_s if full[3] + eps_s <= self.upper[3] else -eps_s
                        q1, q2, q3 = self._signal_probs(float(full[3]) + h, float(full[4]))
                        dmu = (
                            float(full[0]) * (q1 - p1)
                            + float(full[1]) * (q2 - p2)
                            + float(full[2]) * (q3 - p3)
                        ) / h
                    elif fi == 4:
                        h = eps_s if full[4] + eps_s <= self.upper[4] else -eps_s
                        q1, q2, q3 = self._signal_probs(float(full[3]), float(full[4]) + h)
                        dmu = (
                            float(full[0]) * (q1 - p1)
                            + float(full[1]) * (q2 - p2)
                            + float(full[2]) * (q3 - p3)
                        ) / h
                    elif fi == 5:
                        dmu = pb
                    else:
                        dmu = float(full[5]) * bderivs[fi - 6]
                    jmat[:, col] = dr * dmu
                return jmat

            try:
                res = least_squares(
                    fun,
                    seed[free],
                    jac=jac,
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


def _compute_bh_bin_weights(
    edges: np.ndarray,
    asimov_ref: np.ndarray,
    calibrations: dict[str, Any],
    background_model: str,
    mc_bh_template: np.ndarray,
    float_common_shape: bool,
    sig_totals: dict[str, float],
    bh_mc_variance: np.ndarray | None,
) -> np.ndarray | None:
    """Two-step pilot weighting sqrt(mu / (mu + v_mc)) used identically by central fit and toys."""
    if bh_mc_variance is None or background_model == "mc_template":
        return None
    v_mc = np.maximum(np.asarray(bh_mc_variance, dtype=float), 0.0)
    pilot_model = JointMassBHModel(
        edges,
        asimov_ref,
        calibrations,
        background_model=background_model,
        mc_bh_template=mc_bh_template,
        float_common_shape=float_common_shape,
        signal_seed=sig_totals,
        bh_seed=float(mc_bh_template.sum()),
        bh_mc_variance=v_mc,
    )
    mu0 = np.maximum(pilot_model.predict(pilot_model.initial), 1e-9)
    pilot_model.bin_weights = np.sqrt(mu0 / (mu0 + v_mc))
    _, p_step1, _ = pilot_model.solve()
    mu1 = np.maximum(pilot_model.predict(p_step1), 1e-9)
    return np.sqrt(mu1 / (mu1 + v_mc))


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
    bh_mc_covariance: np.ndarray | None = None,
) -> dict[str, Any]:
    """Fit 3 DSCB peaks + continuum to Signal+BH Asimov spectrum and profile intervals."""
    edges = np.asarray(edges, dtype=float)
    bh_expected = np.asarray(bh_expected, dtype=float)
    sig_totals = {s: float(np.sum(signal_means[s])) for s in STATES}
    asimov = sum((np.asarray(signal_means[s], dtype=float) for s in STATES)) + bh_expected

    bin_weights = _compute_bh_bin_weights(
        edges,
        asimov,
        calibrations,
        background_model,
        bh_expected,
        float_common_shape,
        sig_totals,
        bh_mc_variance,
    )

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

    cov_crosscheck = None
    if bh_mc_covariance is not None and background_model != "mc_template":
        cov_arr = np.asarray(bh_mc_covariance, dtype=float)
        if cov_arr.shape == (len(asimov), len(asimov)):
            mu1 = np.maximum(total_fit, 1e-9)
            c_tot = np.diag(mu1) + 0.5 * (cov_arr + cov_arr.T)
            # Small jitter only if needed for numerical Cholesky stability
            eig_min = float(np.min(np.linalg.eigvalsh(c_tot)))
            if eig_min <= 1e-12:
                c_tot = c_tot + (abs(eig_min) + 1e-10) * np.eye(len(asimov))
            chol = np.linalg.cholesky(c_tot)
            w_mat = np.linalg.solve(chol, np.diag(np.sqrt(mu1)))
            free_idx = [int(i) for i in model.active]

            def _expand_cov(p_vec: np.ndarray) -> np.ndarray:
                full_v = nominal.copy()
                full_v[free_idx] = p_vec
                return full_v

            res_cov = least_squares(
                lambda p_vec: w_mat @ poisson_residual(model.observed, model.predict(_expand_cov(p_vec))),
                nominal[free_idx],
                bounds=(model.lower[free_idx], model.upper[free_idx]),
                x_scale="jac",
                ftol=1e-10,
                xtol=1e-10,
                gtol=1e-10,
                max_nfev=4000,
            )
            full_cov = _expand_cov(res_cov.x)
            cov_crosscheck = {
                "converged": bool(res_cov.success),
                "fitted_yields": {
                    "1S": float(full_cov[0]),
                    "2S": float(full_cov[1]),
                    "3S": float(full_cov[2]),
                    "background": float(full_cov[5]),
                },
                "yield_shifts_vs_diagonal": {
                    "1S": float(full_cov[0] - nominal[0]),
                    "2S": float(full_cov[1] - nominal[1]),
                    "3S": float(full_cov[2] - nominal[2]),
                    "background": float(full_cov[5] - nominal[5]),
                },
                "max_abs_signal_yield_shift": float(
                    max(abs(full_cov[j] - nominal[j]) for j in range(3))
                ),
            }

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

    fit_summary: dict[str, Any] = {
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
    if cov_crosscheck is not None:
        fit_summary["full_interbin_covariance_crosscheck"] = cov_crosscheck

    intervals_out = None
    if profile_intervals:
        state_intervals: dict[str, Any] = {}
        for j, s in enumerate(STATES):
            ep = scan_endpoints(j, is_yield=True)
            delta_d_zero = float(max(0.0, profile_at(j, 0.0) - min_dev)) if nominal[j] > 1e-8 else 0.0
            state_intervals[s] = {
                "fitted_yield": _format_interval(
                    float(nominal[j]), ep[0][0], ep[1][0], ep[0][1], ep[1][1]
                ),
                "zero_yield_delta_deviance": delta_d_zero,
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


def propagate_shape_uncertainty_to_intervals(
    intervals: dict[str, Any] | None,
    shape_sigma_by_state: dict[str, float],
    shape_components_by_state: dict[str, dict[str, float]] | None = None,
) -> dict[str, Any] | None:
    """Combine profile-likelihood statistical yield half-widths in quadrature with background-shape uncertainty."""
    if intervals is None:
        return None
    out: dict[str, Any] = {
        "method": "profile_likelihood_stat_quadrature_background_shape",
        "nominal_coverage": intervals.get("nominal_coverage"),
        "target_luminosity_invfb": intervals.get("target_luminosity_invfb"),
        "states": {},
    }
    for s in STATES:
        fy = intervals["states"][s]["fitted_yield"]
        val = float(fy["value"])
        sig_shape = max(0.0, float(shape_sigma_by_state.get(s, 0.0)))
        status = fy["status"]
        err_hi = float(fy["error_high"]) if fy.get("error_high") is not None else None
        err_lo = float(fy["error_low"]) if fy.get("error_low") is not None else None
        tot_hi = math.hypot(err_hi, sig_shape) if err_hi is not None else None
        upper_tot = (val + tot_hi) if tot_hi is not None else None
        if status == "UPPER_BOUND_ONLY" or err_lo is None:
            lower_tot = 0.0 if fy.get("lower") == 0.0 else None
            tot_lo = None
        else:
            raw_lo = math.hypot(err_lo, sig_shape)
            lower_tot = max(0.0, val - raw_lo)
            tot_lo = val - lower_tot
        rec: dict[str, Any] = {
            "value": val,
            "stat_lower": fy.get("lower"),
            "stat_upper": fy.get("upper"),
            "stat_error_low": err_lo,
            "stat_error_high": err_hi,
            "background_shape_sigma": sig_shape,
            "lower": lower_tot,
            "upper": upper_tot,
            "total_error_low": tot_lo,
            "total_error_high": tot_hi,
            "status": status,
        }
        if shape_components_by_state and s in shape_components_by_state:
            rec["shape_shifts_vs_primary"] = dict(shape_components_by_state[s])
        out["states"][s] = rec
    return out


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
    bh_mc_variance: np.ndarray | None = None,
    fit_mc_bh_template: np.ndarray | None = None,
    extra_yield_sigma: dict[str, float] | None = None,
) -> dict[str, Any]:
    """Validate finite-count yield bias, sampling SD, and profile coverage via Poisson toys.

    Uses the exact same finite-template bin weighting ``bh_mc_variance`` as the central fit
    when supplied, supports distinct generation (``bh_expected``) vs calibration
    (``fit_mc_bh_template``) continuum shapes, requires strict convergence and finiteness on
    every profiled state solve, and optionally propagates ``extra_yield_sigma`` (e.g.
    background-shape systematic uncertainty) in quadrature with the profile interval.
    """
    edges = np.asarray(edges, dtype=float)
    bh_gen = np.asarray(bh_expected, dtype=float)
    bh_cal = np.asarray(fit_mc_bh_template, dtype=float) if fit_mc_bh_template is not None else bh_gen
    true_sig = {s: float(np.sum(signal_means[s])) for s in STATES}
    sig_sum = sum((np.asarray(signal_means[s], dtype=float) for s in STATES))
    asimov_gen = sig_sum + bh_gen
    asimov_cal = sig_sum + bh_cal
    threshold = float(chi2.ppf(coverage, 1))

    bin_weights = _compute_bh_bin_weights(
        edges,
        asimov_cal,
        calibrations,
        background_model,
        bh_cal,
        float_common_shape,
        true_sig,
        bh_mc_variance,
    )

    base = JointMassBHModel(
        edges,
        asimov_cal,
        calibrations,
        background_model=background_model,
        mc_bh_template=bh_cal,
        float_common_shape=float_common_shape,
        signal_seed=true_sig,
        bh_seed=float(bh_cal.sum()),
        bh_mc_variance=bh_mc_variance,
        bin_weights=bin_weights,
    )
    _, nom_params, _ = base.solve()

    rng = np.random.default_rng(seed)
    draws = rng.poisson(asimov_gen, size=(n_toys, len(asimov_gen)))
    yields = {s: [] for s in STATES}
    covered = {s: 0 for s in STATES}
    covered_extra = {s: 0 for s in STATES}
    zero_hits = {s: 0 for s in STATES}
    failures = 0
    reoptimized_from_profile = 0

    toy_model = JointMassBHModel(
        edges,
        asimov_cal,
        calibrations,
        background_model=background_model,
        mc_bh_template=bh_cal,
        float_common_shape=float_common_shape,
        signal_seed=true_sig,
        bh_seed=float(bh_cal.sum()),
        bh_mc_variance=bh_mc_variance,
        bin_weights=bin_weights,
    )
    for counts in draws:
        toy_model.set_observed(counts)
        toy_model.initial = np.clip(nom_params.copy(), toy_model.lower, toy_model.upper)
        try:
            d_min, best, ok_min = toy_model.solve(warm_fast=True)
            if not (ok_min and np.isfinite(d_min) and np.all(np.isfinite(best))):
                d_min, best, ok_min = toy_model.solve(warm_fast=False)
            if not (ok_min and np.isfinite(d_min) and np.all(np.isfinite(best))):
                failures += 1
                continue
            toy_model.initial = best.copy()
            d_true_by_j: list[float] = []
            prof_ok = True
            for j, s in enumerate(STATES):
                d_true, p_true, ok_t = toy_model.solve(
                    fixed_index=j, fixed_value=true_sig[s], warm_fast=True
                )
                if not (ok_t and np.isfinite(d_true) and np.all(np.isfinite(p_true))):
                    d_true, p_true, ok_t = toy_model.solve(
                        fixed_index=j, fixed_value=true_sig[s], warm_fast=False
                    )
                if not (ok_t and np.isfinite(d_true) and np.all(np.isfinite(p_true))):
                    prof_ok = False
                    break
                if d_true < d_min - 1e-6:
                    d_re, p_re, ok_re = toy_model.solve(extra_seeds=[p_true], warm_fast=False)
                    if not (ok_re and np.isfinite(d_re) and np.all(np.isfinite(p_re))):
                        prof_ok = False
                        break
                    if d_re < d_min:
                        d_min, best, ok_min = d_re, p_re, True
                        toy_model.initial = best.copy()
                        reoptimized_from_profile += 1
                d_true_by_j.append(float(d_true))

            if (not prof_ok) or (not ok_min) or any((dt - d_min) < -1e-4 for dt in d_true_by_j):
                failures += 1
                continue

            for j, s in enumerate(STATES):
                delta_d = max(0.0, d_true_by_j[j] - d_min)
                yields[s].append(float(best[j]))
                if best[j] <= 1e-6:
                    zero_hits[s] += 1
                if delta_d <= threshold:
                    covered[s] += 1
                sig_ex = max(0.0, float(extra_yield_sigma.get(s, 0.0))) if extra_yield_sigma else 0.0
                if sig_ex > 0.0:
                    diff_sq = (float(best[j]) - float(true_sig[s])) ** 2
                    if delta_d <= 0.0 or diff_sq <= 1e-18:
                        delta_d_tot = 0.0
                    else:
                        delta_d_tot = delta_d / (1.0 + (sig_ex * sig_ex) * delta_d / diff_sq)
                else:
                    delta_d_tot = delta_d
                if delta_d_tot <= threshold:
                    covered_extra[s] += 1
        except RuntimeError:
            failures += 1

    n_ok = n_toys - failures
    out_states = {}
    for s in STATES:
        arr = np.asarray(yields[s], dtype=float)
        cov = covered[s] / n_ok if n_ok > 0 else 0.0
        sd = float(np.std(arr, ddof=1)) if len(arr) > 1 else 0.0
        bias = float(np.mean(arr) - true_sig[s]) if len(arr) else None
        st_rec: dict[str, Any] = {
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
            "profile_coverage_se": math.sqrt(cov * (1.0 - cov) / n_ok) if n_ok > 0 else None,
            "zero_boundary_fraction": float(zero_hits[s] / n_ok) if n_ok > 0 else None,
        }
        if extra_yield_sigma is not None:
            sig_ex = max(0.0, float(extra_yield_sigma.get(s, 0.0)))
            cov_ex = covered_extra[s] / n_ok if n_ok > 0 else 0.0
            st_rec["extra_yield_sigma"] = sig_ex
            st_rec["shape_propagated_coverage"] = cov_ex
            st_rec["shape_propagated_coverage_se"] = (
                math.sqrt(cov_ex * (1.0 - cov_ex) / n_ok) if n_ok > 0 else None
            )
        out_states[s] = st_rec
    return {
        "n_toys": n_toys,
        "successful_toys": n_ok,
        "failed_fraction": float(failures / n_toys) if n_toys > 0 else 0.0,
        "reoptimized_from_profile_count": int(reoptimized_from_profile),
        "weighted_by_bh_mc_variance": bool(bin_weights is not None),
        "background_model": background_model,
        "nominal_coverage": float(coverage),
        "states": out_states,
    }
