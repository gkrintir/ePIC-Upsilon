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
    compute_exact_4body_bh,
    dirac_spinors_u,
    dirac_spinors_v,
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

    # Low-Q2 fiducial Pauli antisymmetrization confirms 1.0x (and rules out 0.5x)
    regimes = saved["identical_electron_pauli_checks_fiducial"]["regimes"]
    for energy in ("9x130", "9x275"):
        r_tag = regimes["q2_lt_0p05"][energy]["pauli_over_labeled_ratio"]
        r_photo = regimes["q2_lt_1p0"][energy]["pauli_over_labeled_ratio"]
        assert 0.98 < r_tag < 1.03
        assert 0.98 < r_photo < 1.08

    # HERA H1 elastic data and GRAPE v1.1 consistency
    h1 = saved["hera_experimental_benchmarks"]["h1_elastic_dimuon_plb583_2004_28"]
    qed_tot = h1["total_elastic_pb"]["independent_qed"]["value"]
    assert abs(qed_tot - h1["total_elastic_pb"]["grape_v1p1"]["value"]) < 1.0
    qed_ups = h1["table5_dsdM_pb_per_GeV"]["8.7_10.6_upsilon_window"]["independent_qed"]["value"]
    assert abs(qed_ups - 1.48) < 0.27

    # Fast deterministic replay check on BDP+EPA and 4-body integrators
    epa_quick = integrate_bdp_epa(9.0, 130.0, 64.0, 196.0, n_samples=15_000, seed=101)
    assert 13.0 < epa_quick["total_pb"][0] < 18.0
    q4_quick = integrate_exact_4body(9.0, 130.0, 64.0, 196.0, n_samples=6_000, batch_size=6_000, seed=101)
    assert 13.0 < q4_quick["bh_labeled_pb"][0] < 16.5
