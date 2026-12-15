"""Unit tests for background-aware differential reoptimization and BH reco histograms."""
from __future__ import annotations

import numpy as np

from analysis.scripts.background.differential_bh import (
    _augment_model_with_background,
    bh_reco_histogram,
    cross_state_reco_histogram,
)
from analysis.scripts.reoptimization.inference import fit_slope, poisson_unfold


def _synthetic_bh_stream(mass_center: float = 9.4603):
    n_cands = 6
    return {
        "generated_sumw": 1000.0,
        "generated_sumw2": 1200.0,
        "n_generated": 1000,
        "reco_mass": np.array([mass_center, mass_center + 0.04, mass_center + 0.13, 9.46, 9.46, 11.2]),
        "reco_W": np.array([45.0, 50.0, 55.0, 40.0, 15.0, 50.0]),
        "sigma_epz": np.array([18.0, 18.1, 17.9, 18.0, 18.0, 18.0]),
        "reco_pT": np.array([0.2, 0.5, 0.3, 0.4, 0.2, 0.2]),
        "reco_y": np.array([0.5, 1.0, 0.8, 0.2, 0.5, 0.5]),
        "tagged": np.array([1, 1, 1, 0, 1, 1], dtype=np.int8),
        "foam_weight": np.array([2.0, 1.5, 1.0, 3.0, 1.0, 1.0], dtype=float),
    }


def test_bh_reco_histogram_windows_and_scaling():
    streams = {"hminus": _synthetic_bh_stream(), "hplus": _synthetic_bh_stream()}
    rates = {
        "hminus": {"cross_section_pb": 20.0, "integration_uncertainty_pb": 1.0},
        "hplus": {"cross_section_pb": 30.0, "integration_uncertainty_pb": 2.0},
    }
    state_cfg = {"state": "1S", "mass": 9.4603, "sigma": 0.053, "br_ee": 0.0238, "visible_xsec_fb": 210.136, "q2_max": 1.0}
    reco_edges = np.array([0.0, 0.15, 0.40, 1.0, 5.0])

    # +-2sigma (= +-0.106 GeV) accepts entries 0 (pT^2=0.04) and 1 (pT^2=0.25), rejects entry 2 (+0.13 GeV)
    cfg_2sig = {"electron_energy": 9.0, "target_lumi_invfb": 2.0, "w_range": [20.0, 100.0], "reco_mass_window_sigma": 2.0}
    h2 = bh_reco_histogram(streams, rates, state_cfg, cfg_2sig, "pt2", reco_edges, 1.0, proton_required=True, bh_scale=1.0)
    # Exposure per helicity = 0.5 * 2.0 * 1000 = 1000 pb^-1; sum(sigma) = 50 pb
    # Bin 0 [0, 0.15): weight 2.0 / 1000 * 1000 * (20 + 30) = 100.0
    # Bin 1 [0.15, 0.40): weight 1.5 / 1000 * 1000 * (20 + 30) = 75.0
    assert np.allclose(h2["expected"], [100.0, 75.0, 0.0, 0.0])
    assert h2["raw_counts"].tolist() == [2, 2, 0, 0]

    # bh_scale = 0.5 halves expected yield and errors linearly
    h2_half = bh_reco_histogram(streams, rates, state_cfg, cfg_2sig, "pt2", reco_edges, 1.0, proton_required=True, bh_scale=0.5)
    assert np.allclose(h2_half["expected"], 0.5 * h2["expected"])
    assert np.allclose(h2_half["mc_error"], 0.5 * h2["mc_error"])

    # +-3sigma (= +-0.159 GeV) additionally admits entry 2 (pT^2 = 0.09, weight 1.0 -> +50.0 in bin 0)
    cfg_3sig = dict(cfg_2sig, reco_mass_window_sigma=3.0)
    h3 = bh_reco_histogram(streams, rates, state_cfg, cfg_3sig, "pt2", reco_edges, 1.0, proton_required=True, bh_scale=1.0)
    assert np.allclose(h3["expected"], [150.0, 75.0, 0.0, 0.0])


def test_cross_state_reco_histogram_excludes_target_state():
    state_cfg = {"state": "2S", "mass": 10.02326, "sigma": 0.056, "br_ee": 0.0191, "visible_xsec_fb": 53.133, "q2_max": 0.01}
    cfg = {"electron_energy": 9.0, "w_range": [20.0, 100.0], "reco_mass_window_sigma": 2.0}
    reco_edges = np.array([0.0, 0.5, 1.0])
    other = {
        "1S": {
            "reco_mass": np.array([10.01, 9.46]),
            "reco_W": np.array([40.0, 40.0]),
            "sigma_epz": np.array([18.0, 18.0]),
            "reco_pT": np.array([0.3, 0.3]),
            "reco_y": np.array([0.5, 0.5]),
            "target_weight": np.array([0.25, 10.0]),
            "proton_ok": np.array([True, True]),
        },
        "2S": {
            "reco_mass": np.array([10.02]),
            "reco_W": np.array([40.0]),
            "sigma_epz": np.array([18.0]),
            "reco_pT": np.array([0.3]),
            "reco_y": np.array([0.5]),
            "target_weight": np.array([15.0]),
            "proton_ok": np.array([True]),
        },
        "3S": {
            "reco_mass": np.array([10.05]),
            "reco_W": np.array([40.0]),
            "sigma_epz": np.array([18.0]),
            "reco_pT": np.array([0.8]),
            "reco_y": np.array([0.5]),
            "target_weight": np.array([0.40]),
            "proton_ok": np.array([True]),
        },
    }
    res = cross_state_reco_histogram(other, "2S", state_cfg, cfg, "pt2", reco_edges, 1.0)
    assert np.allclose(res["expected"], [0.25, 0.40])
    assert "2S" not in res["by_state"]


def test_background_augmented_forward_model_recovers_unbiased_slope_and_truth():
    fine_edges = np.linspace(0.0, 1.0, 21)
    coarse_edges = np.array([0.0, 0.25, 0.50, 1.0])
    reco_edges = np.array([0.0, 0.25, 0.50, 1.0, 5.0])

    true_b = 4.5
    true_amp = 220.0
    lo_f, hi_f = fine_edges[:-1], fine_edges[1:]
    fine_truth = true_amp * (np.exp(-true_b * lo_f) - np.exp(-true_b * hi_f)) / true_b

    # Construct an exact 4 x 20 response matrix aggregating fine bins into coarse reco bins + 2% tail
    resp_fine = np.zeros((4, 20), dtype=float)
    for j in range(20):
        center = 0.5 * (lo_f[j] + hi_f[j])
        c_bin = 0 if center < 0.25 else (1 if center < 0.50 else 2)
        resp_fine[c_bin, j] = 0.78
        resp_fine[3, j] = 0.02

    coarse_truth = np.array([fine_truth[:5].sum(), fine_truth[5:10].sum(), fine_truth[10:].sum()])
    resp_coarse = np.zeros((4, 3), dtype=float)
    for c_i in range(3):
        resp_coarse[c_i, c_i] = 0.78
        resp_coarse[3, c_i] = 0.02

    feed_sig = np.array([0.2, 0.3, 0.5, 2.0])
    sig_reco = resp_fine @ fine_truth + feed_sig

    base_model = {
        "observable": "pt2",
        "truth_edges": fine_edges.tolist(),
        "reco_edges": reco_edges.tolist(),
        "fit_reco_indices": [0, 1, 2],
        "control_reco_indices": [3],
        "response": resp_fine.tolist(),
        "feed_in": feed_sig.tolist(),
        "truth_expected": fine_truth.tolist(),
        "reco_expected": sig_reco.tolist(),
        "coarse": {
            "observable": "pt2",
            "truth_edges": coarse_edges.tolist(),
            "reco_edges": reco_edges.tolist(),
            "fit_reco_indices": [0, 1, 2],
            "control_reco_indices": [3],
            "response": resp_coarse.tolist(),
            "feed_in": feed_sig.tolist(),
            "truth_expected": coarse_truth.tolist(),
            "reco_expected": sig_reco.tolist(),
        },
    }

    # Add realistic non-exponential BH continuum background (flatter in pT^2 than Upsilon)
    bh_bkg = np.array([18.0, 22.0, 35.0, 90.0])
    aug_model = _augment_model_with_background(base_model, bh_bkg)
    observed_sb = sig_reco + bh_bkg

    cfg = {"inference": {"coverage": 0.6826894921370859, "max_slope": 40.0, "b_limit_max": 1000.0}}
    fit_aug = fit_slope(aug_model, observed_sb, cfg)
    assert fit_aug["status"] == "OK_CONDITIONAL"
    assert np.isclose(fit_aug["b"], true_b, rtol=1e-5, atol=1e-5)

    unfolded_aug = poisson_unfold(
        np.asarray(aug_model["coarse"]["response"], dtype=float),
        observed_sb,
        np.asarray(aug_model["coarse"]["feed_in"], dtype=float),
        coarse_truth,
    )
    assert unfolded_aug["truth"] is not None
    assert np.allclose(unfolded_aug["truth"], coarse_truth, rtol=1e-5, atol=1e-5)

    # Confirm that ignoring BH background in the model severely biases the extracted slope downward
    fit_unmodeled = fit_slope(base_model, observed_sb, cfg)
    assert fit_unmodeled["b"] < true_b - 1.5
