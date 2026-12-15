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


def test_diff_cache_fingerprint_rejects_missing_inputs_and_parameter_changes(tmp_path: Path):
    from analysis.scripts.background.run_full_yee_with_bh import (
        _diff_cache_fingerprint,
        _execute_one_diff_run,
    )

    sig_roots = {}
    for s in ("1S", "2S", "3S"):
        p = tmp_path / f"{s}.root"
        p.write_bytes(f"sig-{s}-v1".encode())
        sig_roots[s] = p
    bh_npzs = {}
    for h in ("hminus", "hplus"):
        p = tmp_path / f"{h}.npz"
        p.write_bytes(f"bh-{h}-v1".encode())
        bh_npzs[h] = p

    cfg = {"seed": 20260402, "train_fraction": 0.5}
    rates = {
        "hminus": {"cross_section_pb": 10.0, "integration_uncertainty_pb": 0.2},
        "hplus": {"cross_section_pb": 12.0, "integration_uncertainty_pb": 0.3},
    }
    fp_base = _diff_cache_fingerprint(
        "9x275_L2p5_win2sig_bh1p0", "9x275", cfg, 2.5, 2.0, 1.0, 400, ("pt2", "w"), sig_roots, bh_npzs, rates
    )
    assert fp_base is not None and len(fp_base) == 64

    # Changing toy count (e.g. 400 -> 37), seed, observables, or input contents must invalidate fingerprint
    fp_37 = _diff_cache_fingerprint(
        "9x275_L2p5_win2sig_bh1p0", "9x275", cfg, 2.5, 2.0, 1.0, 37, ("pt2", "w"), sig_roots, bh_npzs, rates
    )
    fp_obs = _diff_cache_fingerprint(
        "9x275_L2p5_win2sig_bh1p0", "9x275", cfg, 2.5, 2.0, 1.0, 400, ("pt2",), sig_roots, bh_npzs, rates
    )
    fp_seed = _diff_cache_fingerprint(
        "9x275_L2p5_win2sig_bh1p0", "9x275", {"seed": 99, "train_fraction": 0.5}, 2.5, 2.0, 1.0, 400, ("pt2", "w"), sig_roots, bh_npzs, rates
    )
    assert len({fp_base, fp_37, fp_obs, fp_seed}) == 4

    # Matching fingerprint hits cache
    cache_file = tmp_path / "9x275_L2p5_win2sig_bh1p0.json"
    cache_file.write_text(json.dumps({"run_key": "9x275_L2p5_win2sig_bh1p0", "cache_fingerprint": fp_base}))
    rk, rec, _, from_cache = _execute_one_diff_run(
        ("9x275_L2p5_win2sig_bh1p0", "9x275", cfg, 2.5, 2.0, 1.0, 400, ("pt2", "w"), sig_roots, bh_npzs, rates, cache_file)
    )
    assert from_cache is True and rec["cache_fingerprint"] == fp_base

    # Missing input file MUST fail with FileNotFoundError even if cache_file exists on disk
    sig_roots["1S"].unlink()
    assert _diff_cache_fingerprint(
        "9x275_L2p5_win2sig_bh1p0", "9x275", cfg, 2.5, 2.0, 1.0, 400, ("pt2", "w"), sig_roots, bh_npzs, rates
    ) is None
    with pytest.raises(FileNotFoundError):
        _execute_one_diff_run(
            ("9x275_L2p5_win2sig_bh1p0", "9x275", cfg, 2.5, 2.0, 1.0, 400, ("pt2", "w"), sig_roots, bh_npzs, rates, cache_file)
        )


def test_unified_bh_mc_error_figure28_and_femc_summary_consistency(tmp_path: Path):
    # 1. Three-way agreement on 9x130 inclusive 10 fb^-1 9.50-9.55 GeV (bin 30): 10.52 unfiltered, 3.24 fiducial
    for rdir, expected_yield, expected_err in (
        (REPO / "analysis/data/bh_yee_results", 197.87, 10.52),
        (REPO / "analysis/data/bh_yee_fiducial", 58.27, 3.24),
    ):
        mass_d = json.loads((rdir / "mass_fits_with_bh.json").read_text())
        te_d = json.loads((rdir / "two_energy_inclusive_bh.json").read_text())
        m_130 = mass_d["9x130_inclusive_L10"]["signal_plus_bh"]["bh_1p0x"]
        te_130 = te_d["bh_1p0x"]["panels"]["full_8_12_GeV"]["quarkonium"]["reco_mass"]["energies"]["9x130"]

        assert m_130["bh_expected_50MeV"][30] == pytest.approx(expected_yield, abs=0.02)
        assert te_130["bh"][30] == pytest.approx(expected_yield, abs=0.02)
        assert m_130["bh_mc_error_50MeV"][30] == pytest.approx(expected_err, abs=0.02)
        assert te_130["bh_mc_error"][30] == pytest.approx(expected_err, abs=0.02)
        assert m_130["bh_mc_error_50MeV"][30] == pytest.approx(te_130["bh_mc_error"][30], rel=1e-9)

        # Verify mass toys used bh_mc_variance weights and recorded zero-yield ΔD + covariance cross-check
        assert m_130["exp_quadratic_toys"]["weighted_by_bh_mc_variance"] is True
        assert "full_interbin_covariance_crosscheck" in m_130["models"]["exp_quadratic"]["fit_summary"]

    # Check 9x130 tagged 10 fb^-1 3S zero-yield delta deviance (~3.94 -> ~2 sigma two-sided 68% interval)
    fid_mass = json.loads((REPO / "analysis/data/bh_yee_fiducial/mass_fits_with_bh.json").read_text())
    iv_3s = fid_mass["9x130_tagged_L10"]["signal_plus_bh"]["bh_1p0x"]["models"]["exp_quadratic"]["intervals"]["states"]["3S"]
    assert iv_3s["fitted_yield"]["status"] == "TWO_SIDED"
    assert iv_3s["zero_yield_delta_deviance"] == pytest.approx(3.94, abs=0.15)

    # 2. Filtered Figure 28 comparison uses matching filtered signal (126.31 + 844.37 = 970.67, not 985.95)
    fid_bh = json.loads((REPO / "analysis/data/bh_yee_fiducial/bh_continuum_summary.json").read_text())
    fig28_fid = fid_bh["projections"]["9x275_tagged_L2p5"]["figure28"]
    sig_sum_fid = sum(sum(fig28_fid[s]) for s in ("1S", "2S", "3S"))
    tot_sum_fid = sum(fig28_fid["signal_plus_bh_expected"])
    assert sig_sum_fid == pytest.approx(126.31, abs=0.05)
    assert tot_sum_fid == pytest.approx(970.67, abs=0.05)
    assert "q2_composition_and_pauli_exchange_audit" in fid_bh
    assert "zeus_upsilon_window_cutflow_audit" in fid_bh

    # 3. fEMC summary fields: non-null toy coverage where run, zero -1 bin counts, common mass windows,
    #    and inclusive topologies 1-4 normalized to h_EventCount (241.50 / 49.15%, 364.81 / 44.33%)
    desc = json.loads((REPO / "analysis/data/femc_descoping/femc_descoping_with_bh.json").read_text())
    for sc in FEMC_SCENARIOS:
        for mkey, mrec in desc["fiducial"]["mass_scenarios"][sc].items():
            assert mrec["toy_status"] == "CONVERGED"
            assert mrec["toy_68pct_coverage_yield_1S"] is not None
            assert 0.50 <= float(mrec["toy_68pct_coverage_yield_1S"]) <= 0.85
            for s in ("1S", "2S", "3S"):
                nom_win = desc["fiducial"]["mass_scenarios"]["nominal"][mkey]["states"][s]["window_pm2sigma_common_GeV"]
                assert mrec["states"][s]["window_pm2sigma_common_GeV"] == nom_win
        for rk, drec in desc["fiducial"]["differential_1S_pt2"][sc].items():
            assert int(drec["n_bins"]) >= 0
            if "9x130_L1_" in rk:
                assert int(drec["n_bins"]) == 0

    for sc in ("remove_outer", "half_plane", "remove_inner"):
        for mrec in desc["unfiltered"]["mass_scenarios"][sc].values():
            assert mrec["toy_status"] == "NOT_RUN_BY_DESIGN"
            assert mrec["toy_68pct_coverage_yield_1S"] is None

    ps_fid = desc["half_plane_geometry_audit"]["phase_space_1S_pm2sigma_profiles"]["fiducial"]
    assert ps_fid["9x130"]["inclusive"]["integrated_peak"]["nominal_signal"] == pytest.approx(241.50, abs=0.05)
    assert ps_fid["9x130"]["inclusive"]["integrated_peak"]["nominal_purity_percent"] == pytest.approx(49.15, abs=0.08)
    assert ps_fid["9x275"]["inclusive"]["integrated_peak"]["nominal_signal"] == pytest.approx(364.81, abs=0.05)
    assert ps_fid["9x275"]["inclusive"]["integrated_peak"]["nominal_purity_percent"] == pytest.approx(44.33, abs=0.08)
    assert ps_fid["9x130"]["tagged"]["integrated_peak"]["nominal_signal"] == pytest.approx(98.69, abs=0.05)
    assert ps_fid["9x275"]["tagged"]["integrated_peak"]["nominal_signal"] == pytest.approx(59.96, abs=0.05)

    # 4. Compact differential summary retains full spectrum coverage, gates, and truth diagnostics
    fid_diff = json.loads((REPO / "analysis/data/bh_yee_fiducial/differential_with_bh.json").read_text())
    w_case = fid_diff["runs"]["9x275_L2p5_win2sig_bh1p0"]["cases"]["1S"]["w"]
    assert w_case["inference_gates"] is not None
    assert w_case["additional_validation_gates"] is not None
    assert w_case["spectrum_inference"]["bin_coverage"] is not None
    n_w_bins = len(w_case["selected_edges"]) - 1
    assert len(w_case["spectrum_inference"]["bin_coverage"]) >= n_w_bins
    assert {int(b["bin"]) for b in w_case["spectrum_inference"]["bin_coverage"]} == set(range(n_w_bins))
    assert w_case["spectrum_inference"]["coarse_unfolded"]["truth_expected"] is not None
    assert w_case["spectrum_inference"]["coarse_unfolded"]["standardized_bias"] is not None
    assert all("truth_value" in pt for pt in w_case["physics_summary"]["points"])

    # 5. Filtered disjoint-template W closure & figure conditional-projection wiring
    w_clos = json.loads((REPO / "analysis/data/bh_yee_fiducial/w_disjoint_closure.json").read_text())
    nat = w_clos["studies"]["9x275_native_5bin_win3sig_L2p5"]
    for h in ("hminus", "hplus"):
        d_a = nat["disjoint_bh_provenance"]["even_A"]["denominators"][h]
        d_b = nat["disjoint_bh_provenance"]["odd_B"]["denominators"][h]
        assert d_a["n_chunks"] == 500 and d_b["n_chunks"] == 500
        assert d_a["n_generated"] == 500_000 and d_b["n_generated"] == 500_000
        assert d_a["generated_sumw"] != d_b["generated_sumw"]
    hi_bin = nat["joint_mass_and_w_response_extraction"]["toy_and_gate_summary"]["per_w_bin"][-1]
    assert hi_bin["w_low_GeV"] == 65.0 and hi_bin["w_high_GeV"] == 100.0
    assert hi_bin["zero_boundary_fraction"] == 0.0
    assert abs(hi_bin["standardized_bias"]) < 0.20

    fig_meta = render_differential_summary(
        fid_diff,
        tmp_path / "diff_status_test.png",
        subtitle_tag="offline daughter fiducial",
        w_closure_data=w_clos,
    )
    assert fig_meta["w_labeled_conditional_projection"] is True
    assert fig_meta["w_disjoint_closure_1S_status"] == "CONDITIONAL_PROJECTION_NOT_VALIDATED"


def test_followup_review_variance_fingerprints_exports_and_systematics(tmp_path: Path, monkeypatch):
    from analysis.scripts.background.project_bh import weighted_efficiency
    from analysis.scripts.background.run_femc_descoping_with_bh import (
        _femc_yee_cache_valid,
        _write_femc_yee_cache_fingerprint,
    )
    from analysis.scripts.background.run_full_yee_with_bh import _diff_imported_code_sha256
    from analysis.scripts.background.two_energy_bh import _bh_ratio_hist_and_cov
    from analysis.scripts.background.w_fiducial_closure import _require_tagged_proton_selection_env

    # 1. Imported analysis & reoptimization modules are included in differential code fingerprint
    code_hashes = _diff_imported_code_sha256()
    for required_mod in (
        "analysis/scripts/background/run_full_yee_with_bh.py",
        "analysis/scripts/background/differential_bh.py",
        "analysis/scripts/background/project_bh.py",
        "analysis/scripts/reoptimization/inference.py",
        "analysis/scripts/reoptimization/response.py",
        "analysis/scripts/reoptimization/stress.py",
        "analysis/scripts/reoptimization/data.py",
    ):
        assert required_mod in code_hashes and len(code_hashes[required_mod]) == 64

    # 2. fEMC stage cache rejects existence-only outputs when fingerprint metadata is missing or stale
    vdir = tmp_path / "variant"
    for sub in ("bh_templates", "bh_candidates", "workspaces/tagged/p"):
        (vdir / sub).mkdir(parents=True)
    (vdir / "bh_templates/t.json").write_text("{}\n")
    (vdir / "bh_candidates/c.npz").write_bytes(b"npz")
    (vdir / "workspaces/tagged/p/mass_bins.csv").write_text("low,high,projected_yield\n")
    rdir = vdir / "yee_results"
    rdir.mkdir()
    (rdir / "bh_continuum_summary.json").write_text("{}\n")
    (rdir / "mass_fits_with_bh.json").write_text("{}\n")

    ok0, fp0 = _femc_yee_cache_valid(
        vdir,
        rdir,
        ("projections", "mass"),
        0,
        required_outputs=("bh_continuum_summary.json", "mass_fits_with_bh.json"),
    )
    assert ok0 is False and fp0 is not None
    _write_femc_yee_cache_fingerprint(rdir, fp0, ("projections", "mass"), 0)
    ok1, _ = _femc_yee_cache_valid(
        vdir,
        rdir,
        ("projections", "mass"),
        0,
        required_outputs=("bh_continuum_summary.json", "mass_fits_with_bh.json"),
    )
    assert ok1 is True
    (vdir / "bh_templates/t.json").write_text('{"changed": 1}\n')
    ok2, _ = _femc_yee_cache_valid(
        vdir,
        rdir,
        ("projections", "mass"),
        0,
        required_outputs=("bh_continuum_summary.json", "mass_fits_with_bh.json"),
    )
    assert ok2 is False

    # 3. w_fiducial_closure rejects inclusive proton-selection environment
    monkeypatch.setenv("YPSILON_PROTON_SELECTION", "inclusive")
    with pytest.raises(ValueError, match="inclusive"):
        _require_tagged_proton_selection_env()
    monkeypatch.delenv("YPSILON_PROTON_SELECTION", raising=False)

    # 4. Exact deterministic fractional-survival (half_plane) variance unity across template and two-energy paths
    rng = np.random.default_rng(20261214)
    w_gen = rng.lognormal(0.0, 0.7, size=500)
    p_surv = np.clip(rng.uniform(-0.3, 1.0, size=500), 0.0, 1.0)
    keep = p_surv > 0.0
    G = float(w_gen.sum())
    Vg = float((w_gen ** 2).sum())
    fw_k = w_gen[keep] * p_surv[keep]
    fw2_k = (w_gen[keep] * p_surv[keep]) ** 2
    fw2c_k = (w_gen[keep] ** 2) * p_surv[keep]
    tpl_syn = {
        "counts": [int(keep.sum())],
        "n_generated": 500,
        "generated_sumw": G,
        "generated_sumw2": Vg,
        "sumw_bins": [float(fw_k.sum())],
        "sumw2_bins": [float(fw2_k.sum())],
        "sumw2_cross_bins": [float(fw2c_k.sum())],
    }
    r_p, v_p = weighted_efficiency(tpl_syn)
    hd_syn = {
        "hminus": {
            "reco_mass": np.full(int(keep.sum()), 9.5),
            "foam_weight": fw_k,
            "foam_weight_sq": fw2_k,
            "foam_weight_cross_sq": fw2c_k,
            "has_fractional_survival": True,
            "proj_scale": np.ones(int(keep.sum())),
            "generated_sumw": G,
            "generated_sumw2": Vg,
            "scale_events": 1.0,
            "selected_8_12": np.ones(int(keep.sum()), dtype=bool),
        },
        "hplus": {
            "reco_mass": np.zeros(0),
            "foam_weight": np.zeros(0),
            "foam_weight_sq": np.zeros(0),
            "foam_weight_cross_sq": np.zeros(0),
            "has_fractional_survival": True,
            "proj_scale": np.zeros(0),
            "generated_sumw": 1.0,
            "generated_sumw2": 0.0,
            "scale_events": 0.0,
            "selected_8_12": np.zeros(0, dtype=bool),
        },
    }
    h_te, v_te, _ = _bh_ratio_hist_and_cov(hd_syn, "reco_mass", np.array([8.0, 12.0]), None, False)
    assert float(r_p[0]) == pytest.approx(float(h_te[0]), rel=1e-12)
    assert float(v_p[0]) == pytest.approx(float(v_te[0]), rel=1e-12)

    # 5. Saved fEMC differential records have non-null component counts; compact differential exports
    #    have non-null slope toy diagnostics, stress max_abs_pull, and Pauli exchange stress; mass fits
    #    include propagated shape uncertainty and independent multi-split coverage audit.
    desc = json.loads((REPO / "analysis/data/femc_descoping/femc_descoping_with_bh.json").read_text())
    n_feasible = 0
    all_femc_diff_maps = list(desc["fiducial"]["differential_1S_pt2"].values()) + [
        desc["unfiltered"]["nominal_differential_1S_pt2"]
    ]
    for rmap in all_femc_diff_maps:
        for rk, drec in rmap.items():
            if int(drec["n_bins"]) > 0:
                n_feasible += 1
                assert drec["signal_reco_in_fit"] is not None and float(drec["signal_reco_in_fit"]) > 0.0
                assert drec["bh_reco_in_fit"] is not None and float(drec["bh_reco_in_fit"]) >= 0.0
                assert drec["cross_state_reco_in_fit"] is not None and float(drec["cross_state_reco_in_fit"]) >= 0.0
    assert n_feasible == 33

    for dpath in (
        REPO / "analysis/data/bh_yee_fiducial/differential_with_bh.json",
        REPO / "analysis/data/bh_yee_results/differential_with_bh.json",
    ):
        dd = json.loads(dpath.read_text())
        pt2_1s = dd["runs"]["9x275_L2p5_win2sig_bh1p0"]["cases"]["1S"]["pt2"]
        sl_inf = pt2_1s["slope_inference"]
        assert sl_inf["toy_bias"] is not None
        assert sl_inf["toy_sd"] is not None and float(sl_inf["toy_sd"]) > 0.0
        assert sl_inf["standardized_bias"] is not None
        assert sl_inf["boundary_fraction"] is not None
        assert sl_inf["failure_fraction"] is not None
        assert sl_inf["coverage_summary"]["n_injected_slopes"] >= 3
        assert all(
            st["max_abs_pull"] is not None
            for st in pt2_1s["stress_shifts"]
            if st["applicability"] == "APPLICABLE"
        )
        assert "pauli_detector_exchange_stress" in pt2_1s
        assert pt2_1s["pauli_detector_exchange_stress"]["max_abs_pull"] is not None

    fid_mass = json.loads((REPO / "analysis/data/bh_yee_fiducial/mass_fits_with_bh.json").read_text())
    inc_275 = fid_mass["9x275_inclusive_L10"]["signal_plus_bh"]["bh_1p0x"]
    assert "exp_cubic" in inc_275["models"]
    assert inc_275["intervals_with_background_shape_uncertainty"] is not None
    sig_1s = inc_275["intervals_with_background_shape_uncertainty"]["states"]["1S"]["background_shape_sigma"]
    assert abs(sig_1s - 30.82) < 0.5
    pauli_mass_chk = inc_275["background_shape_and_cutoff_systematics"]["pauli_detector_mass_shape_check"]
    assert 1.08 < pauli_mass_chk["effective_pauli_over_epic_ratio"] < 1.13
    cutoff_diag = inc_275["background_shape_and_cutoff_systematics"]["lower_boundary_generator_cutoff_diagnostic"]
    assert cutoff_diag["deviance_excised_8p10_12p00"] < 0.45 * cutoff_diag["deviance_full_8p00_12p00"]
    assert abs(cutoff_diag["mapped_yields_from_8p10_12p00_fit"]["1S"] - 496.11) < 8.0
    ms_aud = inc_275["independent_multisplit_coverage_audit"]
    assert ms_aud["n_directions"] == 20 and ms_aud["total_toys"] == 1000
    assert ms_aud["states"]["1S"]["unconditional_mean_shape_propagated_coverage"] > ms_aud["states"]["1S"]["unconditional_mean_stat_coverage"]

    w_clos = json.loads((REPO / "analysis/data/bh_yee_fiducial/w_disjoint_closure.json").read_text())
    assert "9x275_reopt_5bin_win2sig_L2p5" in w_clos["studies"]
    assert "equal_statistics_20chunk_pilot_cut_isolation" in w_clos
    b_hi = w_clos["studies"]["9x275_native_5bin_win3sig_L2p5"]["joint_mass_and_w_response_extraction"]["toy_and_gate_summary"]["per_w_bin"][-1]
    assert "pauli_detector_2d_pull_over_sd" in b_hi
    assert "reverse_B_to_A_delta1_coverage" in b_hi


