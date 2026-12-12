"""Tests for offline daughter-fiducial BH spike excision and rematched fEMC descoping."""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path
import sys

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from analysis.scripts.background.prepare_offline_fiducial_and_femc import (
    FEMC_BARREL_ENDCAP_TRACK_ETA,
    FEMC_SCENARIOS,
    FEMC_SPLIT_TRACK_ETA,
    MAX_ABS_DETA_EE,
    MIN_DAUGHTER_PT_GEV,
    daughter_fiducial_mask,
    femc_acceptance_mask,
    half_plane_survival_prob,
)
from analysis.scripts.background.render_signal_bh_figures import (
    render_differential_summary,
    render_figure28_signal_plus_bh,
    render_two_energy_comparison,
)
from analysis.scripts.background.run_femc_descoping_with_bh import (
    _half_plane_pair_survival_prob,
)

PNG_MAGIC = b"\x89PNG\r\n\x1a\n"


def test_daughter_fiducial_mask_excises_collinear_pole_and_sentinels():
    ep_pt = np.array([3.5, 1.75, 4.2, 4.0, -999.0, np.nan])
    ep_eta = np.array([0.8, 0.5, 2.1, 0.2, -999.0, 0.4])
    em_pt = np.array([3.9, 4.1, 3.8, 1.81, 3.5, 3.5])
    em_eta = np.array([-0.6, -0.4, -0.9, -1.2, 0.1, 0.1])

    mask = daughter_fiducial_mask(ep_pt, ep_eta, em_pt, em_eta)
    assert mask.tolist() == [True, False, False, True, False, False]
    assert MIN_DAUGHTER_PT_GEV == pytest.approx(1.8)
    assert MAX_ABS_DETA_EE == pytest.approx(2.8)


def test_femc_acceptance_mask_partitions_endcap_and_half_plane_cleanly():
    assert FEMC_SCENARIOS == ("nominal", "remove_outer", "half_plane", "remove_inner")
    ep_eta = np.array([0.5, 1.50, 1.80, 1.50, -0.8])
    em_eta = np.array([0.2, 0.30, 0.40, 1.85, 1.671])

    nom = femc_acceptance_mask(ep_eta, em_eta, "nominal")
    ro = femc_acceptance_mask(ep_eta, em_eta, "remove_outer")
    ri = femc_acceptance_mask(ep_eta, em_eta, "remove_inner")

    assert nom.tolist() == [True, True, True, True, True]
    assert ro.tolist() == [True, False, True, False, True]
    assert ri.tolist() == [True, True, False, False, False]
    assert FEMC_BARREL_ENDCAP_TRACK_ETA < FEMC_SPLIT_TRACK_ETA

    # Statistical closure of half_plane realization against exact SO(2) survival probability
    n_mc = 40_000
    ep_eta_mc = np.concatenate([np.full(n_mc, 0.2), np.full(n_mc, 1.6), np.full(n_mc, 1.9)])
    em_eta_mc = np.concatenate([np.full(n_mc, -0.3), np.full(n_mc, 0.1), np.full(n_mc, 1.8)])
    ep_pt_mc = np.full(3 * n_mc, 3.0)
    em_pt_mc = np.full(3 * n_mc, 4.0)
    pair_pt_mc = np.full(3 * n_mc, 5.0)  # dphi = pi/2 -> p_both = 0.25

    hp_mask = femc_acceptance_mask(
        ep_eta_mc,
        em_eta_mc,
        "half_plane",
        eplus_pt=ep_pt_mc,
        eminus_pt=em_pt_mc,
        pair_pt=pair_pt_mc,
        half_plane_seed=42,
    )
    exact_p = half_plane_survival_prob(ep_eta_mc, em_eta_mc, ep_pt_mc, em_pt_mc, pair_pt_mc)
    assert hp_mask[:n_mc].mean() == pytest.approx(1.0, abs=1e-12)
    assert hp_mask[n_mc : 2 * n_mc].mean() == pytest.approx(0.5, abs=0.01)
    assert hp_mask[2 * n_mc :].mean() == pytest.approx(0.25, abs=0.01)
    assert float(hp_mask.mean()) == pytest.approx(float(exact_p.mean()), abs=0.006)


def test_half_plane_pair_survival_exact_azimuthal_limits():
    ep_eta = np.array([0.2, 1.6, 1.8, 1.8, 1.8])
    em_eta = np.array([-0.3, 0.1, 1.9, 1.9, 1.9])
    ep_pt = np.array([4.0, 4.0, 4.0, 4.0, 3.0])
    em_pt = np.array([4.0, 4.0, 4.0, 4.0, 4.0])
    pair_pt = np.array([0.3, 0.3, 0.0, 8.0, 5.0])

    prob, occ = _half_plane_pair_survival_prob(ep_eta, em_eta, ep_pt, em_pt, pair_pt)
    assert np.allclose(prob, [1.0, 0.5, 0.0, 0.5, 0.25], atol=1e-12)
    assert math.isclose(occ["frac_0_in_femc"], 0.2)
    assert math.isclose(occ["frac_1_in_femc"], 0.2)
    assert math.isclose(occ["frac_2_in_femc"], 0.6)


def test_offline_fiducial_bh_results_are_spike_free_and_render(tmp_path: Path):
    fid_dir = REPO / "analysis/data/bh_yee_fiducial"
    bh_sum = json.loads((fid_dir / "bh_continuum_summary.json").read_text())
    mass_data = json.loads((fid_dir / "mass_fits_with_bh.json").read_text())
    diff_data = json.loads((fid_dir / "differential_with_bh.json").read_text())
    te_data = json.loads((fid_dir / "two_energy_inclusive_bh.json").read_text())

    comp_275 = bh_sum["unfiltered_vs_selected_comparison"]["9x275_tagged_L2p5"]
    assert comp_275["mc_error_reduction_factor"] > 15.0
    proj_275 = bh_sum["projections"]["9x275_tagged_L2p5"]
    assert proj_275["bh_template_mc_error_total"] < proj_275["bh_integration_error_total"]
    assert proj_275["bh_template_mc_error_total"] / proj_275["bh_expected_total"] < 0.025

    scen_275 = mass_data["9x275_tagged_L2p5"]
    for s in ("1S", "2S", "3S"):
        ret = scen_275["signal_retention_vs_paper_reference"][s]
        assert 0.87 < ret < 0.92
    bh_bins = np.asarray(scen_275["signal_plus_bh"]["bh_1p0x"]["bh_expected_50MeV"], dtype=float)
    bh_errs = np.asarray(scen_275["signal_plus_bh"]["bh_1p0x"]["bh_mc_error_50MeV"], dtype=float)
    assert float(bh_bins.max() / np.median(bh_bins)) < 2.0
    assert np.all(bh_errs < 0.15 * np.maximum(bh_bins, 1.0))
    assert float(np.linalg.norm(bh_errs) / bh_bins.sum()) < 0.007

    c1s = diff_data["runs"]["9x275_L2p5_win2sig_bh1p0"]["cases"]["1S"]["pt2"]
    assert str(c1s["overall_status"]).startswith("PASS")
    assert 1.8 < float(c1s["physics_summary"]["b_slope_GeVminus2"]) < 3.2

    out1 = tmp_path / "figure28-fiducial-signal-plus-bh.png"
    out2 = tmp_path / "differential-fiducial-signal-plus-bh.png"
    out3 = tmp_path / "two-energy-fiducial-signal-plus-bh.png"
    m1 = render_figure28_signal_plus_bh(
        mass_data, diff_data, out1, subtitle_tag="offline daughter fiducial"
    )
    render_differential_summary(diff_data, out2, subtitle_tag="offline daughter fiducial")
    render_two_energy_comparison(mass_data, te_data, out3, subtitle_tag="offline daughter fiducial")
    assert m1["layout_verified"] is True
    for p in (out1, out2, out3):
        raw = p.read_bytes()
        assert raw[:8] == PNG_MAGIC and len(raw) > 25_000


def test_femc_descoping_with_bh_saved_outputs_selectivity_and_half_plane_parity():
    femc_dir = REPO / "analysis/data/femc_descoping"
    xq2 = json.loads((femc_dir / "femc_xq2_loss_summary.json").read_text())
    desc = json.loads((femc_dir / "femc_descoping_with_bh.json").read_text())
    with (femc_dir / "femc_descoping_summary.csv").open(newline="") as f:
        csv_rows = list(csv.DictReader(f))

    # All 4 scenarios (including half_plane) must be present across xq2, mass, diff, and CSV
    expected_scenarios = {"nominal", "remove_outer", "half_plane", "remove_inner"}
    assert set(desc["fiducial"]["mass_scenarios"].keys()) == expected_scenarios
    assert set(desc["fiducial"]["differential_1S_pt2"].keys()) == expected_scenarios
    assert set(desc["unfiltered"]["mass_scenarios"].keys()) == expected_scenarios
    assert {r["femc_scenario"] for r in csv_rows} == expected_scenarios

    # Denominator invariance & half_plane presence in 2D (x_V, Q^2) audits
    for mode in ("unfiltered", "fiducial"):
        for state in ("1S", "2S", "3S"):
            for energy in ("9x130", "9x275"):
                rec = xq2["modes"][mode][state][energy]
                assert rec["audit_status"] in ("PASS", "WARN")
                assert rec["half_plane_audit_status"] in ("PASS", "WARN")
                assert set(rec["scenarios"].keys()) == expected_scenarios
                for fc in rec["truth_fraction_comparisons"]:
                    assert math.isclose(fc["scenario_over_nominal_truth_fraction"], 1.0, rel_tol=1e-12)
                for sc in rec["truth_shape_comparisons"]:
                    assert math.isclose(sc["truth_shape_total_variation"], 0.0, abs_tol=1e-12)

    # Realized half_plane workspace signal yield must agree closely (<0.4%) with exact SO(2) integral
    fid_ms = desc["fiducial"]["mass_scenarios"]
    hp_exact_275 = desc["half_plane_geometry_audit"]["signal_proton_tagged"]["fiducial"]["9x275"]
    for s in ("1S", "2S", "3S"):
        y_nom = fid_ms["nominal"]["9x275_tagged_L2p5"]["states"][s]["expected_signal"]
        y_ro = fid_ms["remove_outer"]["9x275_tagged_L2p5"]["states"][s]["expected_signal"]
        y_hp = fid_ms["half_plane"]["9x275_tagged_L2p5"]["states"][s]["expected_signal"]
        y_ri = fid_ms["remove_inner"]["9x275_tagged_L2p5"]["states"][s]["expected_signal"]
        assert y_nom > y_ro > y_hp > y_ri > 0.0
        assert (y_hp / y_nom) == pytest.approx(hp_exact_275[s]["half_plane_retention_vs_nominal"], abs=0.004)
        assert (y_ro / y_nom) > 0.85
        assert (y_ri / y_nom) < 0.70

    # Verify BH-vs-signal selectivity audit identifies R_{B/S} > 1 background-favoring regimes
    sel_audit = desc["selectivity_and_performance_loss"]["modes"]
    unf_ro_275 = sel_audit["unfiltered"]["9x275_tagged_L2p5"]["remove_outer"]["1S"]
    assert unf_ro_275["favors_background_8_12"] is True
    assert unf_ro_275["selectivity_R_B_over_S_8_12"] > 1.04
    assert unf_ro_275["excess_lumi_loss_over_window_signal_loss_pp"] > 2.0

    # Forward rapidity y >= 0.8 under fiducial selection also exhibits R_{B/S} > 1 for remove_outer
    y_coarse_275 = desc["half_plane_geometry_audit"]["phase_space_1S_pm2sigma_profiles"]["fiducial"]["9x275"]["tagged"]["y_coarse_profile"]
    fwd_bins = [b for b in y_coarse_275 if b["y_low"] >= 0.8]
    assert len(fwd_bins) == 2
    for b in fwd_bins:
        ro_b = b["scenarios"]["remove_outer"]
        assert ro_b["favors_background"] is True
        assert ro_b["selectivity_R_B_over_S"] > 1.05
        assert ro_b["effective_lumi_loss_percent"] > ro_b["signal_loss_percent"]

    for plot_name in (
        "figure28-fiducial-signal-plus-bh.png",
        "differential-fiducial-signal-plus-bh.png",
        "two-energy-fiducial-signal-plus-bh.png",
        "femc-descoping-signal-plus-bh.png",
    ):
        p = REPO / "docs/plots" / plot_name
        assert p.is_file()
        raw = p.read_bytes()
        assert raw[:8] == PNG_MAGIC and len(raw) > 25_000
