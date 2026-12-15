"""Unit and physics-identity tests for the QED and HERA Bethe-Heitler benchmark."""
from __future__ import annotations

import json
import math

import numpy as np

from analysis.scripts.background.verify_bh_qed_benchmark import (
    DEFAULT_OUTPUT,
    M_E,
    M_MU,
    M_P,
    METRIC,
    compute_epic_seed_estimators,
    compute_exact_4body_bh,
    dirac_spinors_u,
    dirac_spinors_v,
    evaluate_detector_pauli_vs_w_and_mass,
    fold_pauli_q2_composition,
    integrate_bdp_epa,
    integrate_exact_4body,
    mdag_g0,
    slash,
)


def _sample_on_shell_event() -> tuple[np.ndarray, ...]:
    """Construct an exact momentum-conserving on-shell 4-body e- p -> e- p e- e+ event."""
    e_e = 9.0
    ke = math.sqrt(e_e * e_e - M_E * M_E)
    p_p = 130.0
    e_p = math.sqrt(p_p * p_p + M_P * M_P)
    k = np.array([[e_e, 0.0, 0.0, -ke]])
    p = np.array([[e_p, 0.0, 0.0, p_p]])

    # Build a valid point in the CM frame of k + p -> k' + p' + l- + l+
    # Use a simple kinematics construction in the proton rest frame:
    # Let k' scatter by small angle with E' in lab, or solve 2->2 in (k+p - k') CM!
    ko_px, ko_py, ko_pz = 0.25, -0.15, -5.8
    ko_e = math.sqrt(M_E * M_E + ko_px ** 2 + ko_py ** 2 + ko_pz ** 2)
    ko = np.array([[ko_e, ko_px, ko_py, ko_pz]])

    rem = k + p - ko  # total 4-momentum of (p' + q')
    s_rem = float(rem[0, 0] ** 2 - np.sum(rem[0, 1:] ** 2))
    w_rem = math.sqrt(s_rem)
    sll = 100.0  # M_ee = 10 GeV
    m_pair = 10.0

    # In rem rest frame, p' and q' are back-to-back
    e_po_cm = (s_rem + M_P * M_P - sll) / (2.0 * w_rem)
    p_cm = math.sqrt(e_po_cm * e_po_cm - M_P * M_P)
    po_cm = np.array([e_po_cm, 0.3 * p_cm, 0.4 * p_cm, math.sqrt(1.0 - 0.25) * p_cm])
    qp_cm = np.array([w_rem - e_po_cm, -po_cm[1], -po_cm[2], -po_cm[3]])

    # In q' rest frame, l- and l+ are back-to-back with energy 5 GeV
    pl = math.sqrt(0.25 * sll - M_E * M_E)
    dir_l = np.array([0.6, -0.5, math.sqrt(1.0 - 0.61)])
    lm_qcm = np.array([5.0, *(pl * dir_l)])
    lp_qcm = np.array([5.0, *(-pl * dir_l)])

    def boost1(vec: np.ndarray, beta: np.ndarray) -> np.ndarray:
        b2 = float(np.dot(beta, beta))
        gam = 1.0 / math.sqrt(1.0 - b2)
        bp = float(np.dot(beta, vec[1:]))
        g2 = (gam - 1.0) / b2 if b2 > 0 else 0.0
        return np.array([gam * (vec[0] + bp), *(vec[1:] + (g2 * bp + gam * vec[0]) * beta)])

    beta_qcm_to_rem = qp_cm[1:] / qp_cm[0]
    lm_rem = boost1(lm_qcm, beta_qcm_to_rem)
    lp_rem = boost1(lp_qcm, beta_qcm_to_rem)

    beta_rem_to_lab = rem[0, 1:] / rem[0, 0]
    po = boost1(po_cm, beta_rem_to_lab)[None, :]
    lm = boost1(lm_rem, beta_rem_to_lab)[None, :]
    lp = boost1(lp_rem, beta_rem_to_lab)[None, :]
    np.testing.assert_allclose(k + p, ko + po + lm + lp, atol=1e-10)
    assert abs(float((lm + lp)[0, 0] ** 2 - np.sum((lm + lp)[0, 1:] ** 2)) - m_pair ** 2) < 1e-9
    return k, ko, p, po, lm, lp


def test_dirac_spinor_completeness():
    for mass, p3 in ((M_E, [1.7, -2.3, 9.1]), (M_MU, [-0.8, 3.1, 4.2]), (M_P, [0.4, -0.6, 120.0])):
        e0 = math.sqrt(mass * mass + sum(c * c for c in p3))
        p = np.array([[e0, *p3]])
        u = dirac_spinors_u(p, mass)
        v = dirac_spinors_v(p, mass)
        uu = np.einsum("nsi,nsj->nij", u, mdag_g0(u))
        vv = np.einsum("nsi,nsj->nij", v, mdag_g0(v))
        np.testing.assert_allclose(uu, slash(p) + mass * np.eye(4)[None, :, :], atol=1e-10)
        np.testing.assert_allclose(vv, slash(p) - mass * np.eye(4)[None, :, :], atol=1e-10)


def test_ward_identities_and_pauli_antisymmetry():
    k, ko, p, po, lm, lp = _sample_on_shell_event()
    res1 = compute_exact_4body_bh(k, ko, p, po, lm, lp, m_lep=M_E, include_exchange=True, return_amplitudes=True)

    # QED Ward identities: q_mu L_sl^{mu alpha} = 0 and q'_mu E_tl^{mu alpha} = 0
    q_low = (k - ko) * METRIC[None, :]
    qp_low = (lm + lp) * METRIC[None, :]
    ward_sl = np.einsum("nm,ndemr->nder", q_low, res1["L_sl_dir"])
    ward_tl = np.einsum("nm,nhkmr->nhkr", qp_low, res1["E_tl_dir"])
    np.testing.assert_allclose(ward_sl, 0.0, atol=1e-9)
    np.testing.assert_allclose(ward_tl, 0.0, atol=1e-9)

    # Exact Fermi-Dirac antisymmetry under swapping the two final-state electrons (ko, h') <-> (lm, h-)
    res2 = compute_exact_4body_bh(k, lm, p, po, ko, lp, m_lep=M_E, include_exchange=True, return_amplitudes=True)
    m_anti_swapped = np.swapaxes(res2["M_anti"], 2, 3)
    np.testing.assert_allclose(res1["M_anti"], -m_anti_swapped, rtol=1e-11, atol=1e-14)
    np.testing.assert_allclose(res1["msq_anti"], res2["msq_anti"], rtol=1e-11)


def test_saved_qed_literature_validation_consistency():
    saved = json.loads(DEFAULT_OUTPUT.read_text())

    hm130 = saved["epic_box_checks"]["9x130_high_mass_64_to_196_GeV2"]
    hm275 = saved["epic_box_checks"]["9x275_high_mass_64_to_196_GeV2"]
    assert abs(hm130["exact_4body_qed"]["bh_labeled_pb"]["value"] - hm130["epic_benchmark_pb"]["value"]) < 1.0
    se_275 = math.hypot(hm275["epic_benchmark_pb"]["mc_se"], hm275["exact_4body_qed"]["bh_labeled_pb"]["mc_se"])
    assert abs(hm275["exact_4body_qed"]["bh_labeled_pb"]["value"] - hm275["epic_benchmark_pb"]["value"]) < 3.0 * se_275
    assert -4.5 < hm130["qed_relative_to_rate_used_pct"] < -1.5
    assert -12.5 < hm275["qed_relative_to_rate_used_pct"] < -8.5

    # Seed averaging prescriptions match straight 8-seed inverse-variance means
    seeds = saved["epic_seed_averaging_prescriptions"]
    assert abs(seeds["9x130"]["all_8_seeds_inverse_variance_pb"]["value"] - 14.288) < 0.01
    assert abs(seeds["9x130"]["all_8_seeds_inverse_variance_pb"]["mc_se"] - 0.148) < 0.005
    assert abs(seeds["9x275"]["all_8_seeds_inverse_variance_pb"]["value"] - 25.319) < 0.01
    assert abs(seeds["9x275"]["all_8_seeds_inverse_variance_pb"]["mc_se"] - 0.278) < 0.005

    # Low-Q2 fiducial Pauli antisymmetrization confirms 1.0x with correlated multi-seed MC SEs
    regimes = saved["identical_electron_pauli_checks_fiducial"]["regimes"]
    slices = saved["identical_electron_pauli_checks_fiducial"]["exclusive_q2_slices"]
    for energy in ("9x130", "9x275"):
        r_tag = regimes["q2_lt_0p05"][energy]["pauli_over_labeled_ratio"]
        se_tag = regimes["q2_lt_0p05"][energy]["pauli_over_labeled_ratio_mc_se"]
        r_photo = regimes["q2_lt_1p0"][energy]["pauli_over_labeled_ratio"]
        se_photo = regimes["q2_lt_1p0"][energy]["pauli_over_labeled_ratio_mc_se"]
        assert 0.99 < r_tag < 1.015 and 0.0 < se_tag < 0.01
        assert 1.00 < r_photo < 1.07 and 0.0 < se_photo < 0.03
        folded = fold_pauli_q2_composition(
            {"q2_lt_0p05": 0.75, "q2_0p05_to_1p0": 0.12, "q2_1p0_to_10p0": 0.13, "q2_gt_10p0": 0.0},
            slices,
            energy,
        )
        assert 1.00 < folded["effective_pauli_over_labeled_ratio"] < 1.25
        assert folded["effective_pauli_mc_se"] > 0.0

    # Detector-selected Pauli exchange vs (W_reco, m_reco) with exact asymmetric-domain multiplicity
    det_pauli = saved["identical_electron_pauli_checks_fiducial"]["detector_selected_pauli_vs_w_and_mass"]
    assert det_pauli["9x275_q2_lt_1_5bin"]["n_seeds"] == 8
    assert det_pauli["9x275_q2_lt_1_5bin"]["n_per_seed"] == 100_000
    q1_275 = det_pauli["9x275_q2_lt_1_5bin"]["proton_tagged"]
    assert abs(q1_275["overall_8_to_12_GeV"]["pauli_over_epic_ratio"] - 1.0070) < 0.0025
    assert all(0.998 < b["pauli_over_epic_ratio"] < 1.006 for b in q1_275["by_w_reco_bin"][:-1])
    assert abs(q1_275["by_w_reco_bin"][-1]["pauli_over_epic_ratio"] - 1.0540) < 0.015
    q10_275 = det_pauli["9x275_q2_lt_10_5bin"]["proton_tagged"]
    q10_275_4b = det_pauli["9x275_q2_lt_10_4bin"]["proton_tagged"]
    assert 1.06 < q10_275["overall_8_to_12_GeV"]["pauli_over_epic_ratio"] < 1.13
    assert (
        q10_275["overall_8_to_12_GeV"]["pauli_over_epic_ratio"]
        == q10_275_4b["overall_8_to_12_GeV"]["pauli_over_epic_ratio"]
    )
    assert 0.995 < q10_275["by_w_reco_bin"][0]["pauli_over_epic_ratio"] < 1.005
    assert 1.40 < q10_275["by_w_reco_bin"][-1]["pauli_over_epic_ratio"] < 1.75
    assert q10_275["overall_8_to_12_GeV"]["in_box_pauli_over_epic_ratio"] > 1.05
    assert 0.985 < q10_275["overall_8_to_12_GeV"]["quantum_interference_only_ratio"] < 1.005
    assert len(q10_275["ratio_2d_w_by_mass_0p5GeV"]) == 5
    assert len(q10_275["ratio_2d_w_by_mass_0p5GeV"][0]) == 8

    # HERA H1 elastic data (including published Table 5 stat/syst errors across all 5 bins)
    h1 = saved["hera_experimental_benchmarks"]["h1_elastic_dimuon_plb583_2004_28"]
    qed_tot = h1["total_elastic_pb"]["independent_qed"]["value"]
    qed_4b_tot = h1["total_elastic_pb"]["exact_4body_qed_5_to_30GeV"]["value"]
    assert abs(qed_tot - h1["total_elastic_pb"]["grape_v1p1"]["value"]) < 1.0
    assert abs(qed_4b_tot - h1["total_elastic_pb"]["grape_v1p1"]["value"]) < 1.5
    t5 = h1["table5_dsdM_pb_per_GeV"]
    assert t5["5.0_6.8"]["h1_data"] == 6.85
    assert (t5["10.6_12.8"]["h1_stat_err"], t5["10.6_12.8"]["h1_syst_err"]) == (0.13, 0.11)
    assert (t5["12.8_15.9"]["h1_stat_err"], t5["12.8_15.9"]["h1_syst_err"]) == (0.065, 0.052)
    assert abs(t5["5.0_6.8"]["h1_total_err"] - math.hypot(0.40, 0.95)) < 1e-3
    qed_ups = t5["8.7_10.6_upsilon_window"]["independent_qed"]["value"]
    assert abs(qed_ups - 1.48) < 0.27

    # HERA 1.0x vs 0.5x statistical exclusion tests
    hyp = saved["normalization_1p0x_vs_0p5x_hypothesis_tests"]
    assert hyp["h1_table5_5bins_chi2_1p0x"] < 2.0
    assert hyp["h1_table5_exclusion_0p5x_sigma"] > 5.0
    assert hyp["h1_zeus_ee_xsec_exclusion_0p5x_sigma"] > 6.0
    assert hyp["combined_hera_exclusion_0p5x_sigma"] > 8.5

    # Fast deterministic replay check on BDP+EPA, 4-body integrators, detector Pauli, and seed estimators
    bench = json.loads((DEFAULT_OUTPUT.parents[2] / "config/bh_generator_benchmark.json").read_text())
    est = compute_epic_seed_estimators(bench)
    assert abs(est["9x130"]["all_8_seeds_inverse_variance_pb"]["value"] - 14.288) < 0.01
    epa_quick = integrate_bdp_epa(9.0, 130.0, 64.0, 196.0, n_samples=15_000, seed=101)
    assert 13.0 < epa_quick["total_pb"][0] < 18.0
    q4_quick = integrate_exact_4body(9.0, 130.0, 64.0, 196.0, n_samples=6_000, batch_size=6_000, seed=101)
    assert 13.0 < q4_quick["bh_labeled_pb"][0] < 16.5
    det_quick = evaluate_detector_pauli_vs_w_and_mass(
        275.0, [20.0, 65.0, 100.0], q2_max_domain=1.0, n_seeds=4, n_per_seed=5_000, base_seed=901
    )
    assert 1.000 < det_quick["proton_tagged"]["overall_8_to_12_GeV"]["pauli_over_epic_ratio"] < 1.03
    assert det_quick["proton_tagged"]["by_w_reco_bin"][-1]["pauli_over_epic_ratio"] > 1.01

