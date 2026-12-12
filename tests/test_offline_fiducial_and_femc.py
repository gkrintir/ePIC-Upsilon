"""Tests for offline daughter-fiducial BH spike excision and rematched fEMC descoping."""
from __future__ import annotations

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
    FEMC_SPLIT_TRACK_ETA,
    MAX_ABS_DETA_EE,
    MIN_DAUGHTER_PT_GEV,
    daughter_fiducial_mask,
    femc_acceptance_mask,
)
from analysis.scripts.background.render_signal_bh_figures import (
    render_differential_summary,
    render_figure28_signal_plus_bh,
    render_two_energy_comparison,
)
from analysis.scripts.background.run_femc_descoping_with_bh import (
    _half_plane_pair_survival_prob,
)

REPO = Path(__file__).resolve().parents[1]
PNG_MAGIC = b"\x89PNG\r\n\x1a\n"


def test_daughter_fiducial_mask_excises_collinear_pole_and_sentinels():
    ep_pt = np.array([3.5, 1.75, 4.2, 4.0, -999.0, np.nan])
    ep_eta = np.array([0.8, 0.5, 2.1, 0.2, -999.0, 0.4])
    em_pt = np.array([3.9, 4.1, 3.8, 1.81, 3.5, 3.5])
    em_eta = np.array([-0.6, -0.4, -0.9, -1.2, 0.1, 0.1])

    mask = daughter_fiducial_mask(ep_pt, ep_eta, em_pt, em_eta)
    # idx 0: min_pt=3.5 > 1.8, |deta|=1.4 < 2.8 -> True
    # idx 1: ep_pt=1.75 <= 1.8 -> False
    # idx 2: |deta|=3.0 >= 2.8 -> False
    # idx 3: min_pt=1.81 > 1.8, |deta|=1.4 < 2.8 -> True
    # idx 4, 5: sentinel / NaN -> False
    assert mask.tolist() == [True, False, False, True, False, False]
    assert MIN_DAUGHTER_PT_GEV == pytest.approx(1.8)
    assert MAX_ABS_DETA_EE == pytest.approx(2.8)


def test_femc_acceptance_mask_partitions_endcap_cleanly():
    # Barrel (<1.375), outer fEMC ([1.375, 1.671)), inner fEMC (>=1.671)
    ep_eta = np.array([0.5, 1.50, 1.80, 1.50, -0.8])
    em_eta = np.array([0.2, 0.30, 0.40, 1.85, 1.671])

    nom = femc_acceptance_mask(ep_eta, em_eta, "nominal")
    ro = femc_acceptance_mask(ep_eta, em_eta, "remove_outer")
    ri = femc_acceptance_mask(ep_eta, em_eta, "remove_inner")

    assert nom.tolist() == [True, True, True, True, True]
    # remove_outer rejects idx 1 (ep in outer) and idx 3 (ep in outer)
    assert ro.tolist() == [True, False, True, False, True]
    # remove_inner rejects idx 2 (ep in inner), idx 3 (em in inner), idx 4 (em == split)
    assert ri.tolist() == [True, True, False, False, False]
    assert FEMC_BARREL_ENDCAP_TRACK_ETA < FEMC_SPLIT_TRACK_ETA


def test_half_plane_pair_survival_exact_azimuthal_limits():
    # 0 in fEMC -> 1.0; 1 in fEMC -> 0.5; 2 in fEMC back-to-back (pair_pt=0) -> 0.0;
    # 2 in fEMC collinear (pair_pt = ep_pt + em_pt) -> 0.5; orthogonal -> 0.25
    ep_eta = np.array([0.2, 1.6, 1.8, 1.8, 1.8])
    em_eta = np.array([-0.3, 0.1, 1.9, 1.9, 1.9])
    ep_pt = np.array([4.0, 4.0, 4.0, 4.0, 3.0])
    em_pt = np.array([4.0, 4.0, 4.0, 4.0, 4.0])
    pair_pt = np.array([0.3, 0.3, 0.0, 8.0, 5.0])  # 3-4-5 right triangle -> dphi = pi/2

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

    # Verify >15x total ratio-estimator MC error reduction (coherent denominator + numerator)
    # and that residual MC error (2.15%) is smaller than generator integration error (4.39%)
    comp_275 = bh_sum["unfiltered_vs_selected_comparison"]["9x275_tagged_L2p5"]
    assert comp_275["mc_error_reduction_factor"] > 15.0
    proj_275 = bh_sum["projections"]["9x275_tagged_L2p5"]
    assert proj_275["bh_template_mc_error_total"] < proj_275["bh_integration_error_total"]
    assert proj_275["bh_template_mc_error_total"] / proj_275["bh_expected_total"] < 0.025

    # Verify uniform ~89% Upsilon(1S,2S,3S) signal retention and <0.7% uncorrelated shape error
    scen_275 = mass_data["9x275_tagged_L2p5"]
    for s in ("1S", "2S", "3S"):
        ret = scen_275["signal_retention_vs_paper_reference"][s]
        assert 0.87 < ret < 0.92
    bh_bins = np.asarray(scen_275["signal_plus_bh"]["bh_1p0x"]["bh_expected_50MeV"], dtype=float)
    bh_errs = np.asarray(scen_275["signal_plus_bh"]["bh_1p0x"]["bh_mc_error_50MeV"], dtype=float)
    assert float(bh_bins.max() / np.median(bh_bins)) < 2.0
    assert np.all(bh_errs < 0.15 * np.maximum(bh_bins, 1.0))
    assert float(np.linalg.norm(bh_errs) / bh_bins.sum()) < 0.007

    # Verify Upsilon(1S) pT^2 slope passes conditional validation with 400 toys
    c1s = diff_data["runs"]["9x275_L2p5_win2sig_bh1p0"]["cases"]["1S"]["pt2"]
    assert str(c1s["overall_status"]).startswith("PASS")
    assert 1.8 < float(c1s["physics_summary"]["b_slope_GeVminus2"]) < 3.2

    # Verify all 3 fiducial figures render cleanly without layout overlap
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


def test_femc_descoping_with_bh_saved_outputs_and_ordering():
    femc_dir = REPO / "analysis/data/femc_descoping"
    xq2 = json.loads((femc_dir / "femc_xq2_loss_summary.json").read_text())
    desc = json.loads((femc_dir / "femc_descoping_with_bh.json").read_text())

    # Denominator invariance: truth fractions & shapes must match nominal identically
    for mode in ("unfiltered", "fiducial"):
        for state in ("1S", "2S", "3S"):
            for energy in ("9x130", "9x275"):
                rec = xq2["modes"][mode][state][energy]
                assert rec["audit_status"] in ("PASS", "WARN")
                for fc in rec["truth_fraction_comparisons"]:
                    assert math.isclose(fc["scenario_over_nominal_truth_fraction"], 1.0, rel_tol=1e-12)
                for sc in rec["truth_shape_comparisons"]:
                    assert math.isclose(sc["truth_shape_total_variation"], 0.0, abs_tol=1e-12)

    # Ordering: nominal > remove_outer > half_plane > remove_inner for all 3 Upsilon states
    fid_ms = desc["fiducial"]["mass_scenarios"]
    hp_275 = desc["half_plane_geometry_audit"]["signal_proton_tagged"]["fiducial"]["9x275"]
    for s in ("1S", "2S", "3S"):
        y_nom = fid_ms["nominal"]["9x275_tagged_L2p5"]["states"][s]["expected_signal"]
        y_ro = fid_ms["remove_outer"]["9x275_tagged_L2p5"]["states"][s]["expected_signal"]
        y_hp = y_nom * hp_275[s]["half_plane_retention_vs_nominal"]
        y_ri = fid_ms["remove_inner"]["9x275_tagged_L2p5"]["states"][s]["expected_signal"]
        assert y_nom > y_ro > y_hp > y_ri > 0.0
        assert (y_ro / y_nom) > 0.85
        assert (y_ri / y_nom) < 0.70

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
