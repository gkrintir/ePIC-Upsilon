"""Unit tests for simultaneous 3-state Upsilon + Bethe–Heitler continuum mass fits."""
from __future__ import annotations

import numpy as np
import pytest

from analysis.scripts.background.mass_fit_bh import (
    STATES,
    continuum_probabilities,
    fit_and_profile_mass_bh,
    run_mass_fit_toys,
)
from upsilon_esr.reconstruction import MASSES, mass_probabilities


def _synthetic_calibrations():
    shapes = {
        "1S": (MASSES["1S"] - 0.004, 0.055, 1.4, 3.2, 1.8, 4.0),
        "2S": (MASSES["2S"] - 0.004, 0.060, 1.4, 3.2, 1.8, 4.0),
        "3S": (MASSES["3S"] - 0.004, 0.064, 1.4, 3.2, 1.8, 4.0),
    }
    names = ("mean_GeV", "sigma_core_GeV", "alpha_left", "n_left", "alpha_right", "n_right")
    out = {}
    for s, vals in shapes.items():
        out[s] = {
            "state": s,
            "converged": True,
            "shape_mismatch_flag": False,
            "parameters": {n: {"value": v} for n, v in zip(names, vals)},
        }
    return out, shapes


def test_continuum_probabilities_normalize_and_match_slope():
    edges = np.linspace(8.0, 12.0, 81)
    p_quad = continuum_probabilities(edges, "exp_quadratic", np.array([-0.85, 0.12]))
    p_lin = continuum_probabilities(edges, "exp_linear", np.array([-0.85]))
    assert p_quad.shape == (80,)
    assert np.isclose(p_quad.sum(), 1.0, rtol=0, atol=1e-14)
    assert np.isclose(p_lin.sum(), 1.0, rtol=0, atol=1e-14)
    assert p_lin[0] > p_lin[-1]

    with pytest.raises(ValueError, match="mc_template"):
        continuum_probabilities(edges, "mc_template", np.zeros(0))


def test_simultaneous_fit_recovers_signal_and_continuum_parameters():
    edges = np.linspace(8.0, 12.0, 81)
    calibrations, raw_shapes = _synthetic_calibrations()

    true_yields = {"1S": 92.0, "2S": 18.0, "3S": 14.0}
    true_offset = -0.003
    true_wscale = 1.04
    signal_means = {}
    for s in STATES:
        sh = np.array(raw_shapes[s], dtype=float)
        sh[0] = MASSES[s] + true_offset
        sh[1] *= true_wscale
        signal_means[s] = true_yields[s] * mass_probabilities(edges, sh)

    bh_true = 3500.0 * continuum_probabilities(edges, "exp_quadratic", np.array([-0.92, 0.14]))

    res = fit_and_profile_mass_bh(
        edges,
        signal_means,
        calibrations,
        bh_true,
        luminosity_invfb=2.5,
        background_model="exp_quadratic",
        float_common_shape=True,
        profile_intervals=True,
    )
    summary = res["fit_summary"]
    assert summary["converged"]
    assert summary["poisson_deviance"] < 1e-8
    assert not summary["at_parameter_bound"]
    for s in STATES:
        assert np.isclose(summary["states"][s]["fitted_yield"], true_yields[s], rtol=1e-4, atol=1e-3)
        iv = res["intervals"]["states"][s]["fitted_yield"]
        assert iv["lower"] <= iv["value"] <= iv["upper"]
    assert np.isclose(summary["background"]["fitted_yield"], 3500.0, rtol=1e-4, atol=1e-2)
    assert np.isclose(summary["common_mass_offset_GeV"], true_offset, atol=1e-4)
    assert np.isclose(summary["common_width_scale"], true_wscale, rtol=1e-4)

    res_mc = fit_and_profile_mass_bh(
        edges,
        signal_means,
        calibrations,
        bh_true,
        luminosity_invfb=2.5,
        background_model="mc_template",
        float_common_shape=True,
        profile_intervals=True,
    )
    assert res_mc["fit_summary"]["converged"]
    assert np.isclose(res_mc["fit_summary"]["states"]["1S"]["fitted_yield"], 92.0, rtol=1e-4)


def test_low_yield_state_on_large_continuum_uses_lower_at_zero_interval():
    edges = np.linspace(8.0, 12.0, 81)
    calibrations, raw_shapes = _synthetic_calibrations()
    signal_means = {
        s: y * mass_probabilities(edges, np.array(raw_shapes[s], dtype=float))
        for s, y in (("1S", 40.0), ("2S", 4.0), ("3S", 1.2))
    }
    bh_true = 4000.0 * continuum_probabilities(edges, "exp_linear", np.array([-0.7]))
    res = fit_and_profile_mass_bh(
        edges,
        signal_means,
        calibrations,
        bh_true,
        luminosity_invfb=1.0,
        background_model="exp_linear",
        profile_intervals=True,
    )
    iv_1s = res["intervals"]["states"]["1S"]["fitted_yield"]
    iv_3s = res["intervals"]["states"]["3S"]["fitted_yield"]
    assert iv_1s["status"] == "TWO_SIDED"
    assert iv_3s["status"] == "LOWER_AT_ZERO"
    assert iv_3s["lower"] == 0.0
    assert iv_3s["upper"] > iv_3s["value"]


def test_poisson_toys_execute_and_report_coverage():
    edges = np.linspace(8.0, 12.0, 81)
    calibrations, raw_shapes = _synthetic_calibrations()
    signal_means = {
        s: y * mass_probabilities(edges, np.array(raw_shapes[s], dtype=float))
        for s, y in (("1S", 120.0), ("2S", 30.0), ("3S", 25.0))
    }
    bh_true = 800.0 * continuum_probabilities(edges, "exp_quadratic", np.array([-0.6, 0.05]))
    toys = run_mass_fit_toys(
        edges,
        signal_means,
        calibrations,
        bh_true,
        background_model="exp_quadratic",
        n_toys=30,
        seed=42,
    )
    assert toys["successful_toys"] == 30
    assert toys["failed_fraction"] == 0.0
    assert 0.4 <= toys["states"]["1S"]["profile_coverage"] <= 0.95


def test_exp_cubic_shape_propagation_and_strict_profile_failure_rejection(monkeypatch):
    from analysis.scripts.background.mass_fit_bh import (
        JointMassBHModel,
        propagate_shape_uncertainty_to_intervals,
    )

    edges = np.linspace(8.0, 12.0, 81)
    calibrations, raw_shapes = _synthetic_calibrations()
    signal_means = {
        s: y * mass_probabilities(edges, np.array(raw_shapes[s], dtype=float))
        for s, y in (("1S", 95.0), ("2S", 22.0), ("3S", 16.0))
    }
    bh_cubic = 1500.0 * continuum_probabilities(edges, "exp_cubic", np.array([-0.80, -0.11, 0.09]))
    res_cub = fit_and_profile_mass_bh(
        edges,
        signal_means,
        calibrations,
        bh_cubic,
        luminosity_invfb=2.5,
        background_model="exp_cubic",
        profile_intervals=True,
    )
    assert res_cub["fit_summary"]["converged"]
    assert res_cub["fit_summary"]["poisson_deviance"] < 1e-8
    assert res_cub["fit_summary"]["states"]["1S"]["fitted_yield"] == pytest.approx(95.0, rel=1e-4)

    prop = propagate_shape_uncertainty_to_intervals(
        res_cub["intervals"], {"1S": 12.0, "2S": 4.0, "3S": 3.0}
    )
    assert prop is not None
    s1 = prop["states"]["1S"]
    assert s1["total_error_high"] == pytest.approx(
        float(np.hypot(s1["stat_error_high"], 12.0)), rel=1e-10
    )
    assert s1["total_error_low"] == pytest.approx(
        float(np.hypot(s1["stat_error_low"], 12.0)), rel=1e-10
    )

    # Verify strict profile failure rejection: if a fixed-yield profile solve fails (ok_t=False),
    # run_mass_fit_toys MUST count the toy as failed rather than accepting it.
    orig_solve = JointMassBHModel.solve

    def _fail_on_fixed_index(self, fixed_index=None, fixed_value=None, extra_seeds=None, warm_fast=False):
        dev, params, ok = orig_solve(
            self,
            fixed_index=fixed_index,
            fixed_value=fixed_value,
            extra_seeds=extra_seeds,
            warm_fast=warm_fast,
        )
        if fixed_index == 1:
            return dev, params, False
        return dev, params, ok

    monkeypatch.setattr(JointMassBHModel, "solve", _fail_on_fixed_index)
    toys_fail = run_mass_fit_toys(
        edges,
        signal_means,
        calibrations,
        bh_cubic,
        background_model="exp_quadratic",
        n_toys=5,
        seed=99,
        extra_yield_sigma={"1S": 5.0, "2S": 2.0, "3S": 2.0},
    )
    assert toys_fail["successful_toys"] == 0
    assert toys_fail["failed_fraction"] == 1.0

