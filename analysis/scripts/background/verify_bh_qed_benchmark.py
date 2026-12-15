#!/usr/bin/env python3
"""First-principles QED and HERA literature benchmark for high-mass Bethe-Heitler rates.

Cross-checks the EpIC v1.1.8 / PARTONS 5.0.0 elastic e- p -> e- p e+ e- cross sections
(14.94 +- 0.35 pb at 9x130 GeV and 27.27 +- 1.21 pb at 9x275 GeV over 64 < Q'^2 < 196 GeV^2)
and resolves the identical-electron 1.0x vs 0.5x prescription (EpIC issue #33) using:

  1. Berger, Diehl & Pire, Eur. Phys. J. C 23 (2002) 675 [hep-ph/0110062], Eqs. (15)-(20),
     convolved with the Equivalent Photon Approximation flux (Deja et al., Phys. Rev. D 107,
     094035 (2023) [arXiv:2303.13668], Eq. (103)).
  2. Heller, Keil & Vanderhaeghen, Phys. Rev. D 104, 073007 (2021) [arXiv:2108.02088],
     Eqs. (5)-(13), and Abe (GRAPE-Dilepton v1.1), Comput. Phys. Commun. 136 (2001) 126
     [hep-ph/0012029], full 4-body Q^2 > 0 Dirac-spinor QED including spacelike two-photon
     fusion (BH_SL), timelike bremsstrahlung conversion (BH_TL), and Pauli-antisymmetrized
     identical-electron exchange (1/2! |M_dir - M_ex|^2).
  3. Experimental HERA benchmarks:
     - H1 Collaboration, Phys. Lett. B 583 (2004) 28 [hep-ex/0311015], Sect. 4.2 & Table 5
       (elastic ep -> e mu+ mu- p differential cross section across 5.0-15.9 GeV).
     - H1 and ZEUS Collaborations, JHEP 0910 (2009) 013 [arXiv:0907.3627], Table 4
       (photoproduction e+e- vs mu+mu- cross sections).
     - ZEUS Collaboration, Phys. Lett. B 680 (2009) 4 [arXiv:0903.4205], Table 1
       (exclusive Upsilon + BH photoproduction B/S ratio in 9.0-10.7 GeV).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
from typing import Any

import numpy as np

REPO = Path(__file__).resolve().parents[3]
BENCHMARK_JSON = REPO / "analysis/config/bh_generator_benchmark.json"
DEFAULT_OUTPUT = REPO / "analysis/data/bh_pilot/qed_literature_validation.json"

ALPHA = 1.0 / 137.035999084
E_CHG = math.sqrt(4.0 * math.pi * ALPHA)
HBARC2_PB = 0.3893793721e9  # GeV^-2 to pb
M_P = 0.93827208816
M_E = 0.00051099895
M_MU = 0.1056583755
MU_P = 2.79284734463

I2 = np.eye(2, dtype=np.complex128)
Z2 = np.zeros((2, 2), dtype=np.complex128)
SIGMA = [
    np.array([[0, 1], [1, 0]], dtype=np.complex128),
    np.array([[0, -1j], [1j, 0]], dtype=np.complex128),
    np.array([[1, 0], [0, -1]], dtype=np.complex128),
]
GAMMA0 = np.block([[I2, Z2], [Z2, -I2]])
GAMMA = np.zeros((4, 4, 4), dtype=np.complex128)
GAMMA[0] = GAMMA0
for _idx_s, _sig in enumerate(SIGMA, start=1):
    GAMMA[_idx_s] = np.block([[Z2, _sig], [-_sig, Z2]])
METRIC = np.array([1.0, -1.0, -1.0, -1.0])
GAMMA_LOW = METRIC[:, None, None] * GAMMA


def proton_ff_dipole(t: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Standard dipole proton Dirac F1(t) and Pauli F2(t) form factors (t < 0)."""
    ge = (1.0 - t / 0.71) ** (-2)
    gm = MU_P * ge
    tau = -t / (4.0 * M_P * M_P)
    f1 = (ge + tau * gm) / (1.0 + tau)
    f2 = (gm - ge) / (1.0 + tau)
    return f1, f2


def slash(v: np.ndarray) -> np.ndarray:
    """Feynman slash v_mu gamma^mu for v of shape (N, 4) -> (N, 4, 4)."""
    return (
        v[:, 0, None, None] * GAMMA[0]
        - v[:, 1, None, None] * GAMMA[1]
        - v[:, 2, None, None] * GAMMA[2]
        - v[:, 3, None, None] * GAMMA[3]
    )


def mdag_g0(sp: np.ndarray) -> np.ndarray:
    """Dirac adjoint bar(psi) = psi^dagger gamma^0 for sp of shape (N, 2, 4)."""
    return np.einsum("nsi,ij->nsj", sp.conj(), GAMMA0)


def dirac_spinors_u(p: np.ndarray, mass: float) -> np.ndarray:
    """Dirac spinors u(p, s), s=0,1 normalized to bar(u)u = 2m. Shape: (N, 2, 4)."""
    e_val = p[:, 0]
    px, py, pz = p[:, 1], p[:, 2], p[:, 3]
    norm = np.sqrt(np.maximum(e_val + mass, 1e-18))
    out = np.zeros((len(p), 2, 4), dtype=np.complex128)
    out[:, 0, 0] = norm
    out[:, 0, 2] = pz / norm
    out[:, 0, 3] = (px + 1j * py) / norm
    out[:, 1, 1] = norm
    out[:, 1, 2] = (px - 1j * py) / norm
    out[:, 1, 3] = -pz / norm
    return out


def dirac_spinors_v(p: np.ndarray, mass: float) -> np.ndarray:
    """Dirac antiparticle spinors v(p, s), s=0,1 with bar(v)v = -2m. Shape: (N, 2, 4)."""
    e_val = p[:, 0]
    px, py, pz = p[:, 1], p[:, 2], p[:, 3]
    norm = np.sqrt(np.maximum(e_val + mass, 1e-18))
    out = np.zeros((len(p), 2, 4), dtype=np.complex128)
    out[:, 0, 0] = (px - 1j * py) / norm
    out[:, 0, 1] = -pz / norm
    out[:, 0, 3] = norm
    out[:, 1, 0] = -pz / norm
    out[:, 1, 1] = -(px + 1j * py) / norm
    out[:, 1, 2] = -norm
    return out


def mdot(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return a[:, 0] * b[:, 0] - a[:, 1] * b[:, 1] - a[:, 2] * b[:, 2] - a[:, 3] * b[:, 3]


def boost_to_lab(vecs: np.ndarray, beta_vec: np.ndarray) -> np.ndarray:
    """Boost 4-vectors vecs (N, 4) by 3-velocity beta_vec (N, 3)."""
    b2 = np.sum(beta_vec * beta_vec, axis=1)
    gamma = 1.0 / np.sqrt(np.maximum(1.0 - b2, 1e-18))
    bp = np.sum(beta_vec * vecs[:, 1:], axis=1)
    g2 = np.where(b2 > 1e-16, (gamma - 1.0) / np.maximum(b2, 1e-18), 0.5)
    e_new = gamma * (vecs[:, 0] + bp)
    p_new = vecs[:, 1:] + (g2 * bp + gamma * vecs[:, 0])[:, None] * beta_vec
    return np.column_stack([e_new, p_new])


def compute_exact_4body_bh(
    k: np.ndarray,
    k_out: np.ndarray,
    p: np.ndarray,
    p_out: np.ndarray,
    l_minus: np.ndarray,
    l_plus: np.ndarray,
    m_lep: float,
    include_exchange: bool = False,
    return_amplitudes: bool = False,
    q_direct_override: np.ndarray | None = None,
    q2_direct_override: np.ndarray | None = None,
    d1_direct_override: np.ndarray | None = None,
    d2_direct_override: np.ndarray | None = None,
) -> dict[str, np.ndarray]:
    """Evaluate exact 4-body QED BH spin-averaged |M|^2 = (1/4) sum_{spins} |M|^2."""
    delta = p_out - p
    t = mdot(delta, delta)
    f1, f2 = proton_ff_dipole(t)
    p_sum = p + p_out

    u_p = dirac_spinors_u(p, M_P)
    ubar_p = mdag_g0(dirac_spinors_u(p_out, M_P))
    g_part = np.einsum("nsa,mab,ntb->nstm", ubar_p, GAMMA, u_p, optimize=True)
    s_part = np.einsum("nsa,nta->nst", ubar_p, u_p, optimize=True)
    jp = (
        (f1 + f2)[:, None, None, None] * g_part
        - (f2 / (2.0 * M_P))[:, None, None, None] * s_part[:, :, :, None] * p_sum[:, None, None, :]
    )
    jp_low = jp * METRIC[None, None, None, :]

    u_k = dirac_spinors_u(k, M_E)
    v_lp = dirac_spinors_v(l_plus, m_lep)
    i4 = np.eye(4, dtype=np.complex128)[None, :, :]

    def eval_direct(
        ko: np.ndarray,
        lm: np.ndarray,
        m_ko: float,
        m_lm: float,
        q_ov: np.ndarray | None = None,
        q2_ov: np.ndarray | None = None,
        d1_ov: np.ndarray | None = None,
        d2_ov: np.ndarray | None = None,
    ):
        q = q_ov if q_ov is not None else (k - ko)
        qp = lm + l_plus
        q2 = q2_ov if q2_ov is not None else (-mdot(q, q))
        sll = mdot(qp, qp)

        ubar_ko = mdag_g0(dirac_spinors_u(ko, m_ko))
        ubar_lm = mdag_g0(dirac_spinors_u(lm, m_lm))

        # Spacelike two-photon fusion (Heller Eq. 5 / DMSW22 BH2)
        je_low = np.einsum("nha,mab,nkb->nhkm", ubar_ko, GAMMA_LOW, u_k, optimize=True)
        p1 = lm - q
        d1 = d1_ov if d1_ov is not None else (-q2 - 2.0 * mdot(lm, q))
        p2 = q - l_plus
        d2 = d2_ov if d2_ov is not None else (-q2 - 2.0 * mdot(l_plus, q))
        sl_p1 = (slash(p1) + m_lm * i4) / d1[:, None, None]
        sl_p2 = (slash(p2) + m_lm * i4) / d2[:, None, None]

        l_sl = (
            np.einsum("ndi,mia,nab,rbj,nej->ndemr", ubar_lm, GAMMA, sl_p1, GAMMA, v_lp, optimize=True)
            + np.einsum("ndi,ria,nab,mbj,nej->ndemr", ubar_lm, GAMMA, sl_p2, GAMMA, v_lp, optimize=True)
        )
        t_sl = np.einsum("ndemr,nstr->ndemst", l_sl, jp_low, optimize=True)
        pref_sl = -(E_CHG ** 4) / (q2 * t)
        m_sl = pref_sl[:, None, None, None, None, None, None] * np.einsum(
            "nhkm,ndemst->nkhdest", je_low, t_sl, optimize=True
        )

        # Timelike bremsstrahlung conversion (Heller Eq. 6 / DMSW22 BH1)
        jl_low = np.einsum("nda,mab,neb->ndem", ubar_lm, GAMMA_LOW, v_lp, optimize=True)
        k1 = ko + qp
        dk1 = sll + 2.0 * mdot(ko, qp)
        k2 = k - qp
        dk2 = sll - 2.0 * mdot(k, qp)
        sl_k1 = (slash(k1) + M_E * i4) / dk1[:, None, None]
        sl_k2 = (slash(k2) + M_E * i4) / dk2[:, None, None]
        e_tl = (
            np.einsum("nhi,mia,nab,rbj,nkj->nhkmr", ubar_ko, GAMMA, sl_k1, GAMMA, u_k, optimize=True)
            + np.einsum("nhi,ria,nab,mbj,nkj->nhkmr", ubar_ko, GAMMA, sl_k2, GAMMA, u_k, optimize=True)
        )
        t_tl = np.einsum("nhkmr,nstr->nhkmst", e_tl, jp_low, optimize=True)
        pref_tl = +(E_CHG ** 4) / (sll * t)
        m_tl = pref_tl[:, None, None, None, None, None, None] * np.einsum(
            "ndem,nhkmst->nkhdest", jl_low, t_tl, optimize=True
        )
        return m_sl, m_tl, l_sl, e_tl

    m_sl_dir, m_tl_dir, l_sl_dir, e_tl_dir = eval_direct(
        k_out,
        l_minus,
        M_E,
        m_lep,
        q_ov=q_direct_override,
        q2_ov=q2_direct_override,
        d1_ov=d1_direct_override,
        d2_ov=d2_direct_override,
    )
    m_dir = m_sl_dir + m_tl_dir
    out: dict[str, np.ndarray] = {
        "msq_sl_dir": 0.25 * np.sum(np.abs(m_sl_dir) ** 2, axis=(1, 2, 3, 4, 5, 6)),
        "msq_tl_dir": 0.25 * np.sum(np.abs(m_tl_dir) ** 2, axis=(1, 2, 3, 4, 5, 6)),
        "msq_dir": 0.25 * np.sum(np.abs(m_dir) ** 2, axis=(1, 2, 3, 4, 5, 6)),
    }
    if return_amplitudes:
        out["L_sl_dir"] = l_sl_dir
        out["E_tl_dir"] = e_tl_dir
        out["M_dir"] = m_dir
    if include_exchange:
        m_sl_ex_raw, m_tl_ex_raw, _, _ = eval_direct(l_minus, k_out, M_E, M_E)
        m_ex = np.swapaxes(m_sl_ex_raw + m_tl_ex_raw, 2, 3)
        m_anti = m_dir - m_ex
        out["msq_ex"] = 0.25 * np.sum(np.abs(m_ex) ** 2, axis=(1, 2, 3, 4, 5, 6))
        out["msq_anti"] = 0.25 * np.sum(np.abs(m_anti) ** 2, axis=(1, 2, 3, 4, 5, 6))
        if return_amplitudes:
            out["M_anti"] = m_anti
    return out


def integrate_bdp_epa(
    e_beam: float,
    p_beam: float,
    q2p_min: float,
    q2p_max: float,
    *,
    q2_max_cut: float = 10.0,
    abs_t_min: float = 1e-4,
    abs_t_max: float = 2.0,
    theta_min: float = 0.031416,
    theta_max: float = 3.110177,
    m_lep: float = M_E,
    hera_h1_cuts: bool = False,
    n_samples: int = 800_000,
    seed: int = 42,
) -> dict[str, tuple[float, float]]:
    """Berger-Diehl-Pire (hep-ph/0110062 Eqs. 15-20) convolved with EPA photon flux."""
    rng = np.random.default_rng(seed)
    kz = -math.sqrt(e_beam * e_beam - M_E * M_E)
    p0 = math.sqrt(p_beam * p_beam + M_P * M_P)
    s_ep = (e_beam + p0) ** 2 - (kz + p_beam) ** 2
    beta_prf_to_lab = np.array([0.0, 0.0, p_beam / p0])

    if hera_h1_cuts:
        inv_hi, inv_lo = 1.0 / q2p_min, 1.0 / q2p_max
        q2p = 1.0 / (inv_lo + (inv_hi - inv_lo) * rng.random(n_samples))
        jac_q2p = (q2p * q2p) * (inv_hi - inv_lo)
    else:
        ln_lo, ln_hi = math.log(q2p_min), math.log(q2p_max)
        q2p = np.exp(ln_lo + (ln_hi - ln_lo) * rng.random(n_samples))
        jac_q2p = q2p * (ln_hi - ln_lo)

    w2_min = (M_P + np.sqrt(q2p)) ** 2
    y_min = np.clip((w2_min - M_P * M_P) / (s_ep - M_P * M_P), 1e-7, 0.999999)
    ln_y_lo, ln_y_hi = np.log(y_min), math.log(0.9999)
    y = np.exp(ln_y_lo + (ln_y_hi - ln_y_lo) * rng.random(n_samples))
    jac_y = y * np.maximum(ln_y_hi - ln_y_lo, 0.0)

    w2 = M_P * M_P + y * (s_ep - M_P * M_P)
    w = np.sqrt(w2)
    r_val = np.sqrt(np.maximum((w2 - q2p - M_P * M_P) ** 2 - 4.0 * q2p * M_P * M_P, 0.0))
    q_cm = (w2 - M_P * M_P) / (2.0 * w)
    qp0_cm = (w2 + q2p - M_P * M_P) / (2.0 * w)
    qp_cm = r_val / (2.0 * w)

    # Cancellation-safe |t|_min = 2 q_cm (qp0_cm - qp_cm) - Q'^2 = Q'^2 [2 q_cm / (qp0_cm + qp_cm) - 1]
    abs_t0 = np.maximum(q2p * ((2.0 * q_cm) / np.maximum(qp0_cm + qp_cm, 1e-30) - 1.0), 1e-12)
    abs_t1 = 2.0 * q_cm * (qp0_cm + qp_cm) - q2p
    t_lo = np.maximum(abs_t_min, abs_t0)
    t_hi = np.minimum(abs_t_max, abs_t1)
    valid = (t_hi > t_lo) & (r_val > 0) & (0.9999 > y_min)

    ln_t_lo = np.log(np.where(valid, t_lo, 1e-6))
    ln_t_hi = np.log(np.where(valid, t_hi, 2.0))
    abs_t = np.exp(ln_t_lo + (ln_t_hi - ln_t_lo) * rng.random(n_samples))
    t = -abs_t
    jac_t = abs_t * np.where(valid, ln_t_hi - ln_t_lo, 0.0)

    beta = np.sqrt(np.maximum(1.0 - 4.0 * m_lep * m_lep / q2p, 0.0))
    if hera_h1_cuts:
        cos_th = -1.0 + 2.0 * rng.random(n_samples)
        jac_cth = np.full(n_samples, 2.0)
    else:
        c_max, c_min = math.cos(theta_min), math.cos(theta_max)
        eta_hi = np.arctanh(beta * c_max)
        eta_lo = np.arctanh(beta * c_min)
        eta = eta_lo + (eta_hi - eta_lo) * rng.random(n_samples)
        cos_th = np.tanh(eta) / beta
        jac_cth = (1.0 - (beta * cos_th) ** 2) * (eta_hi - eta_lo) / beta
    sin_th = np.sqrt(np.maximum(1.0 - cos_th * cos_th, 0.0))
    phi = 2.0 * math.pi * rng.random(n_samples)
    jac_phi = 2.0 * math.pi

    cos_tcm = np.clip((t - q2p + 2.0 * q_cm * qp0_cm) / np.maximum(2.0 * q_cm * qp_cm, 1e-30), -1.0, 1.0)
    sin_tcm = np.sqrt(np.maximum(1.0 - cos_tcm * cos_tcm, 0.0))
    delta_t = r_val * sin_tcm / (2.0 * w)

    a = beta * r_val * cos_th
    c_b = (q2p * (w2 - M_P * M_P - q2p) + t * (w2 - M_P * M_P + q2p)) / np.maximum(r_val, 1e-30)
    d_b = 2.0 * (w2 - M_P * M_P) * np.sqrt(q2p) * delta_t / np.maximum(r_val, 1e-30)
    u_lq = np.clip((c_b * cos_th - d_b * sin_th * np.cos(phi)) / np.maximum(q2p - t, 1e-30), -1.0, 1.0)
    b = beta * (q2p - t) * u_lq
    one_minus_b2_u2 = (4.0 * m_lep * m_lep / q2p) + (beta * beta) * np.maximum(1.0 - u_lq * u_lq, 0.0)
    l_prop = np.maximum(0.25 * ((q2p - t) ** 2) * one_minus_b2_u2, 1e-30)

    f1, f2 = proton_ff_dipole(t)
    ff_e = f1 * f1 - (t / (4.0 * M_P * M_P)) * f2 * f2
    ff_m = (f1 + f2) ** 2
    a_term = (
        (w2 - M_P * M_P) ** 2 * delta_t * delta_t
        - t * a * (a + b)
        - M_P * M_P * b * b
        - t * (4.0 * M_P * M_P - t) * q2p
        + (m_lep * m_lep / l_prop)
        * (((q2p - t) * (a + b) - (w2 - M_P * M_P) * b) ** 2 + t * (4.0 * M_P * M_P - t) * (q2p - t) ** 2)
    )
    b_term = (
        (q2p + t) ** 2
        + b * b
        + 8.0 * m_lep * m_lep * q2p
        - (4.0 * m_lep * m_lep * (t + 2.0 * m_lep * m_lep) / l_prop) * (q2p - t) ** 2
    )
    dsigma_gp = (
        (ALPHA ** 3 / (4.0 * math.pi * (w2 - M_P * M_P) ** 2))
        * (beta / (abs_t * l_prop))
        * (ff_e * (a_term / abs_t) + ff_m * (0.5 * b_term))
        * HBARC2_PB
    )

    q2_min = (M_E * M_E * y * y) / np.maximum(1.0 - y, 1e-12)
    q2_cap = 0.25 * q2p if hera_h1_cuts else np.full(n_samples, q2_max_cut)
    q2_kin_max = np.minimum(q2_cap, np.maximum(y * (s_ep - M_P * M_P) - (w2_min - M_P * M_P), 0.0))
    valid &= q2_kin_max > q2_min
    q2_hi = np.where(valid, q2_kin_max, q2_min * 1.0001)
    flux_y = (ALPHA / (2.0 * math.pi)) * (
        ((1.0 + (1.0 - y) ** 2) / y) * np.log(q2_hi / q2_min)
        - (2.0 * (1.0 - y) / y) * (1.0 - q2_min / q2_hi)
    )

    if hera_h1_cuts:
        q0_prf = (w2 - M_P * M_P) / (2.0 * M_P)
        qp0_prf = q0_prf + t / (2.0 * M_P)
        qp_abs_prf = np.sqrt(np.maximum(qp0_prf * qp0_prf - q2p, 0.0))
        cos_q_prf = -(t - q2p + 2.0 * q0_prf * qp0_prf) / np.maximum(2.0 * q0_prf * qp_abs_prf, 1e-30)
        valid &= (qp_abs_prf > 0) & (np.abs(cos_q_prf) <= 1.0)
        cos_q_prf = np.clip(cos_q_prf, -1.0, 1.0)
        sin_q_prf = np.sqrt(np.maximum(1.0 - cos_q_prf * cos_q_prf, 0.0))
        phi_glob = 2.0 * math.pi * rng.random(n_samples)
        qp_prf = np.column_stack([
            qp0_prf,
            qp_abs_prf * sin_q_prf * np.cos(phi_glob),
            qp_abs_prf * sin_q_prf * np.sin(phi_glob),
            qp_abs_prf * cos_q_prf,
        ])
        p_prf = np.zeros((n_samples, 4))
        p_prf[:, 0] = M_P
        q_prf = np.column_stack([q0_prf, np.zeros(n_samples), np.zeros(n_samples), -q0_prf])
        po_prf = p_prf + q_prf - qp_prf

        beta_to_cm = -qp_prf[:, 1:] / np.maximum(qp_prf[:, 0, None], 1e-30)
        p_cm = boost_to_lab(p_prf, beta_to_cm)
        po_cm = boost_to_lab(po_prf, beta_to_cm)
        e3 = -po_cm[:, 1:]
        e3 /= np.maximum(np.linalg.norm(e3, axis=1, keepdims=True), 1e-30)
        pp_perp = p_cm[:, 1:] - np.sum(p_cm[:, 1:] * e3, axis=1, keepdims=True) * e3
        e1 = pp_perp / np.maximum(np.linalg.norm(pp_perp, axis=1, keepdims=True), 1e-30)
        e2 = np.cross(e3, e1)
        dir_lm = (sin_th * np.cos(phi))[:, None] * e1 + (sin_th * np.sin(phi))[:, None] * e2 + cos_th[:, None] * e3
        e_l = 0.5 * np.sqrt(q2p)
        p_l = e_l * beta
        lm_prf = boost_to_lab(np.column_stack([e_l, p_l[:, None] * dir_lm]), -beta_to_cm)
        lp_prf = boost_to_lab(np.column_stack([e_l, -p_l[:, None] * dir_lm]), -beta_to_cm)
        lm_lab = boost_to_lab(lm_prf, np.broadcast_to(beta_prf_to_lab, (n_samples, 3)))
        lp_lab = boost_to_lab(lp_prf, np.broadcast_to(beta_prf_to_lab, (n_samples, 3)))

        pt_m = np.hypot(lm_lab[:, 1], lm_lab[:, 2])
        pt_p = np.hypot(lp_lab[:, 1], lp_lab[:, 2])
        p_m = np.linalg.norm(lm_lab[:, 1:], axis=1)
        p_p = np.linalg.norm(lp_lab[:, 1:], axis=1)
        th_m = np.degrees(np.arccos(np.clip(lm_lab[:, 3] / np.maximum(p_m, 1e-30), -1.0, 1.0)))
        th_p = np.degrees(np.arccos(np.clip(lp_lab[:, 3] / np.maximum(p_p, 1e-30), -1.0, 1.0)))
        m_pair = np.sqrt(q2p)
        valid &= (
            (m_pair > 5.0)
            & (np.maximum(pt_m, pt_p) > 2.0)
            & (np.minimum(pt_m, pt_p) > 1.75)
            & (th_m > 20.0)
            & (th_m < 160.0)
            & (th_p > 20.0)
            & (th_p < 160.0)
        )

    weights = np.where(valid, flux_y * dsigma_gp * jac_q2p * jac_y * jac_t * jac_cth * jac_phi, 0.0)
    out = {"total_pb": (float(np.mean(weights)), float(np.std(weights, ddof=1) / math.sqrt(n_samples)))}
    if hera_h1_cuts:
        m_pair = np.sqrt(q2p)
        for blo, bhi in ((5.0, 6.8), (6.8, 8.7), (8.7, 10.6), (10.6, 12.8), (12.8, 15.9)):
            wb = np.where((m_pair >= blo) & (m_pair < bhi), weights / (bhi - blo), 0.0)
            out[f"dsdM_{blo}_{bhi}_pb_per_GeV"] = (
                float(np.mean(wb)),
                float(np.std(wb, ddof=1) / math.sqrt(n_samples)),
            )
    return out


def integrate_exact_4body(
    e_beam: float,
    p_beam: float,
    sll_min: float,
    sll_max: float,
    *,
    q2_min_cut: float | None = None,
    q2_max_cut: float = 10.0,
    abs_t_min: float = 1e-4,
    abs_t_max: float = 2.0,
    theta_min: float = 0.031416,
    theta_max: float = 3.110177,
    w_min_cut: float | None = None,
    w_max_cut: float | None = None,
    m_lep: float = M_E,
    mode: str = "epic_box",
    n_samples: int = 240_000,
    batch_size: int = 20_000,
    seed: int = 101,
) -> dict[str, tuple[float, float]]:
    """Integrate Heller-Keil-Vanderhaeghen Eq. (13) exact 4-body QED cross section."""
    rng = np.random.default_rng(seed)

    ke = math.sqrt(e_beam * e_beam - M_E * M_E)
    pp = p_beam
    ep_p = math.sqrt(pp * pp + M_P * M_P)
    s_ep = float((e_beam + ep_p) ** 2 - (pp - ke) ** 2)
    beta_prf_to_lab = np.array([0.0, 0.0, pp / ep_p])
    e_e_prf = (s_ep - M_P * M_P - M_E * M_E) / (2.0 * M_P)
    p_e_prf = math.sqrt(e_e_prf * e_e_prf - M_E * M_E)

    c_max, c_min = math.cos(theta_min), math.cos(theta_max)
    acc: dict[str, list[np.ndarray]] = {}

    n_done = 0
    while n_done < n_samples:
        nb = min(batch_size, n_samples - n_done)
        n_done += nb

        ln_sll_lo, ln_sll_hi = math.log(sll_min), math.log(sll_max)
        sll = np.exp(ln_sll_lo + (ln_sll_hi - ln_sll_lo) * rng.random(nb))
        jac_sll = sll * (ln_sll_hi - ln_sll_lo)

        w2_min = (M_P + np.sqrt(sll)) ** 2
        if w_min_cut is not None:
            w2_min = np.maximum(w2_min, w_min_cut * w_min_cut)
        yeff_min = np.clip((w2_min - M_P * M_P) / (s_ep - M_P * M_P), 1e-7, 0.99999)
        yeff_max = 0.9999
        if w_max_cut is not None:
            yeff_max = min(0.9999, max(1e-6, (w_max_cut * w_max_cut - M_P * M_P) / (s_ep - M_P * M_P)))
        ln_y_lo, ln_y_hi = np.log(yeff_min), math.log(yeff_max)
        yeff = np.exp(ln_y_lo + np.maximum(ln_y_hi - ln_y_lo, 0.0) * rng.random(nb))
        w2 = M_P * M_P + yeff * (s_ep - M_P * M_P)
        jac_w2 = (s_ep - M_P * M_P) * yeff * np.maximum(ln_y_hi - ln_y_lo, 0.0)

        y0 = (w2 - M_P * M_P) / (2.0 * M_P * e_e_prf)
        q2_lo = np.maximum(0.8 * M_E * M_E * y0 * y0 / np.maximum(1.0 - y0, 1e-9), 1e-16)
        if q2_min_cut is not None and q2_min_cut > 0.0:
            q2_lo = np.maximum(q2_lo, q2_min_cut)
        q2_hi = np.minimum(q2_max_cut, np.maximum(2.0 * M_P * (e_e_prf - M_E) - (w2 - M_P * M_P), 1e-15))
        valid = (q2_hi > q2_lo) & (ln_y_hi > ln_y_lo)
        ln_q2_lo = np.log(q2_lo)
        ln_q2_hi = np.log(np.where(valid, q2_hi, q2_lo * 1.01))
        q2 = np.exp(ln_q2_lo + (ln_q2_hi - ln_q2_lo) * rng.random(nb))
        jac_q2 = q2 * np.where(valid, ln_q2_hi - ln_q2_lo, 0.0)

        q0_prf = (w2 - M_P * M_P + q2) / (2.0 * M_P)
        ko_e_prf = e_e_prf - q0_prf
        valid &= ko_e_prf > M_E
        ko_p_prf = np.sqrt(np.maximum(ko_e_prf * ko_e_prf - M_E * M_E, 0.0))
        q2_min_exact = (2.0 * M_E * M_E * q0_prf * q0_prf) / np.maximum(
            e_e_prf * ko_e_prf + p_e_prf * ko_p_prf - M_E * M_E, 1e-30
        )
        q2_max_exact = 2.0 * (e_e_prf * ko_e_prf + p_e_prf * ko_p_prf - M_E * M_E)
        valid &= (q2 >= q2_min_exact) & (q2 <= q2_max_exact)

        y_true = q0_prf / e_e_prf
        xb_true = q2 / np.maximum(2.0 * M_P * q0_prf, 1e-30)
        valid &= (y_true > 0.0) & (y_true < 1.0) & (xb_true > 0.0) & (xb_true < 1.0)

        q_abs_prf = np.sqrt(np.maximum(q0_prf * q0_prf + q2, 0.0))
        valid &= q_abs_prf > 0
        # Exact cancellation-free 1 - cos(theta_kq):
        num_1mc = q2 * (4.0 * e_e_prf * ko_e_prf - q2 - 4.0 * M_E * M_E) - 4.0 * M_E * M_E * q0_prf * q0_prf
        den_1mc = 2.0 * p_e_prf * q_abs_prf * (2.0 * p_e_prf * q_abs_prf + 2.0 * e_e_prf * q0_prf + q2)
        one_m_cos_kq = num_1mc / np.maximum(den_1mc, 1e-30)
        valid &= (one_m_cos_kq >= 0.0) & (one_m_cos_kq <= 2.0)
        one_m_cos_kq = np.clip(one_m_cos_kq, 0.0, 2.0)
        cos_kq = 1.0 - one_m_cos_kq
        sin_kq = np.sqrt(np.maximum(one_m_cos_kq * (2.0 - one_m_cos_kq), 0.0))

        w = np.sqrt(w2)
        lam_in = (w2 - M_P * M_P + q2) ** 2 + 4.0 * M_P * M_P * q2
        lam_out = (w2 - sll - M_P * M_P) ** 2 - 4.0 * sll * M_P * M_P
        valid &= (lam_in > 0) & (lam_out > 0)
        q_cm = np.sqrt(np.maximum(lam_in, 0.0)) / (2.0 * w)
        q0_cm = (w2 - q2 - M_P * M_P) / (2.0 * w)
        qp_cm = np.sqrt(np.maximum(lam_out, 0.0)) / (2.0 * w)
        qp0_cm = (w2 + sll - M_P * M_P) / (2.0 * w)

        abs_t0 = -(-q2 + sll - 2.0 * (q0_cm * qp0_cm - q_cm * qp_cm))
        abs_t1 = -(-q2 + sll - 2.0 * (q0_cm * qp0_cm + q_cm * qp_cm))
        t_lo = np.maximum(abs_t_min, abs_t0)
        t_hi = np.minimum(abs_t_max, abs_t1)
        valid &= t_hi > t_lo
        ln_t_lo = np.log(np.where(valid, t_lo, 1e-5))
        ln_t_hi = np.log(np.where(valid, t_hi, 2.0))
        abs_t = np.exp(ln_t_lo + (ln_t_hi - ln_t_lo) * rng.random(nb))
        t = -abs_t
        jac_t = abs_t * np.where(valid, ln_t_hi - ln_t_lo, 0.0)

        phi_e = 2.0 * math.pi * rng.random(nb)
        jac_phi_e = 2.0 * math.pi
        phi_global = 2.0 * math.pi * rng.random(nb)

        p_trf = np.zeros((nb, 4))
        p_trf[:, 0] = M_P
        q_trf = np.column_stack([q0_prf, np.zeros(nb), np.zeros(nb), -q_abs_prf])
        k_trf = np.column_stack([
            np.full(nb, e_e_prf),
            p_e_prf * sin_kq * np.cos(phi_e),
            p_e_prf * sin_kq * np.sin(phi_e),
            -p_e_prf * cos_kq,
        ])
        ko_trf = k_trf - q_trf

        qp0_trf = q0_prf + t / (2.0 * M_P)
        qp_abs_trf = np.sqrt(np.maximum(qp0_trf * qp0_trf - sll, 0.0))
        valid &= qp_abs_trf > 0
        cos_q_trf = -(t + q2 - sll + 2.0 * q0_prf * qp0_trf) / np.maximum(2.0 * q_abs_prf * qp_abs_trf, 1e-30)
        valid &= np.abs(cos_q_trf) <= 1.0
        cos_q_trf = np.clip(cos_q_trf, -1.0, 1.0)
        sin_q_trf = np.sqrt(np.maximum(1.0 - cos_q_trf * cos_q_trf, 0.0))
        qp_trf = np.column_stack([qp0_trf, qp_abs_trf * sin_q_trf, np.zeros(nb), qp_abs_trf * cos_q_trf])
        po_trf = p_trf + q_trf - qp_trf

        beta_to_qp_cm = -qp_trf[:, 1:] / np.maximum(qp_trf[:, 0, None], 1e-30)
        p_in_cm = boost_to_lab(p_trf, beta_to_qp_cm)
        po_in_cm = boost_to_lab(po_trf, beta_to_qp_cm)
        q_in_cm = boost_to_lab(q_trf, beta_to_qp_cm)

        e3 = -po_in_cm[:, 1:]
        e3 /= np.maximum(np.linalg.norm(e3, axis=1, keepdims=True), 1e-30)
        p_perp = p_in_cm[:, 1:] - np.sum(p_in_cm[:, 1:] * e3, axis=1, keepdims=True) * e3
        p_perp_norm = np.linalg.norm(p_perp, axis=1, keepdims=True)
        fallback = np.column_stack([-e3[:, 2], np.zeros(nb), e3[:, 0]])
        fb_small = np.linalg.norm(fallback, axis=1, keepdims=True) < 1e-6
        fallback = np.where(fb_small, np.column_stack([np.zeros(nb), -e3[:, 2], e3[:, 1]]), fallback)
        fallback /= np.maximum(np.linalg.norm(fallback, axis=1, keepdims=True), 1e-30)
        e1 = np.where(p_perp_norm > 1e-10, p_perp / np.maximum(p_perp_norm, 1e-30), fallback)
        e2 = np.cross(e3, e1)

        beta_l = np.sqrt(np.maximum(1.0 - 4.0 * m_lep * m_lep / sll, 0.0))

        d1_exact: np.ndarray | None = None
        d2_exact: np.ndarray | None = None
        if mode in ("eic_fiducial", "hera_h1", "zeus_upsilon"):
            b_eff = 0.96
            eta_hi = math.atanh(b_eff * c_max)
            eta_lo = math.atanh(b_eff * c_min)
            choose_uni = rng.random(nb) < 0.5
            cth_uni = c_min + (c_max - c_min) * rng.random(nb)
            eta_s = eta_lo + (eta_hi - eta_lo) * rng.random(nb)
            cth_art = np.tanh(eta_s) / b_eff
            cos_th_l = np.where(choose_uni, cth_uni, cth_art)
            pdf_uni = 1.0 / (c_max - c_min)
            pdf_art = b_eff / ((eta_hi - eta_lo) * (1.0 - (b_eff * cos_th_l) ** 2))
            sin_th_l = np.sqrt(np.maximum(1.0 - cos_th_l * cos_th_l, 0.0))
            phi_l = 2.0 * math.pi * rng.random(nb)
            jac_om_l = (2.0 * math.pi) / (0.5 * pdf_uni + 0.5 * pdf_art)
            dir_lm = (
                (sin_th_l * np.cos(phi_l))[:, None] * e1
                + (sin_th_l * np.sin(phi_l))[:, None] * e2
                + cos_th_l[:, None] * e3
            )
        else:
            # Propagator-pole-aligned sampling along q_in_cm in the pair rest frame:
            # (l_- - q)^2 - m^2 = -Q^2 - E_q sqrt(sll) + |q| sqrt(sll) beta_l cos(theta_lq)
            q_cm_vec = q_in_cm[:, 1:]
            q_cm_abs = np.maximum(np.linalg.norm(q_cm_vec, axis=1, keepdims=True), 1e-30)
            eq3 = q_cm_vec / q_cm_abs
            tmp_q = np.column_stack([-eq3[:, 2], np.zeros(nb), eq3[:, 0]])
            tq_sm = np.linalg.norm(tmp_q, axis=1, keepdims=True) < 1e-6
            tmp_q = np.where(tq_sm, np.column_stack([np.zeros(nb), -eq3[:, 2], eq3[:, 1]]), tmp_q)
            eq1 = tmp_q / np.maximum(np.linalg.norm(tmp_q, axis=1, keepdims=True), 1e-30)
            eq2 = np.cross(eq3, eq1)

            denom_a = q2 + q_in_cm[:, 0] * np.sqrt(sll)
            denom_b = q_cm_abs[:, 0] * np.sqrt(sll) * beta_l
            # Exact cancellation-free 1 - beta_q_eff:
            # denom_a^2 - denom_b^2 = Q^2 |t| + 4 m_lep^2 |q_cm|^2 > 0
            diff_ab_sq = q2 * abs_t + 4.0 * m_lep * m_lep * (q_cm_abs[:, 0] ** 2)
            one_m_bq = diff_ab_sq / np.maximum(denom_a * (denom_a + denom_b), 1e-30)
            beta_q_eff = denom_b / np.maximum(denom_a, 1e-30)
            eta_q = 0.5 * np.log(np.maximum(2.0 - one_m_bq, 1e-30) / np.maximum(one_m_bq, 1e-30))
            u_q = -eta_q + 2.0 * eta_q * rng.random(nb)
            tanh_u = np.tanh(u_q)
            sech2_u = 1.0 / (np.cosh(np.clip(u_q, -40.0, 40.0)) ** 2)
            cos_lq = np.clip(tanh_u / np.maximum(beta_q_eff, 1e-12), -1.0, 1.0)
            # Cancellation-free 1 - cos^2(theta_lq) via sinh(eta_q - |u_q|):
            abs_u = np.abs(u_q)
            one_m_cos2_lq = (
                np.sinh(np.maximum(eta_q - abs_u, 0.0))
                * (beta_q_eff + np.abs(tanh_u))
                / np.maximum((beta_q_eff ** 2) * np.cosh(np.clip(eta_q, -40.0, 40.0)) * np.cosh(np.clip(abs_u, -40.0, 40.0)), 1e-30)
            )
            sin_lq = np.sqrt(np.maximum(one_m_cos2_lq, 0.0))
            phi_lq = 2.0 * math.pi * rng.random(nb)
            jac_om_l = 2.0 * math.pi * sech2_u * (2.0 * eta_q) / np.maximum(beta_q_eff, 1e-12)
            d1_exact = -denom_a * (2.0 / (np.exp(np.clip(2.0 * u_q, -80.0, 80.0)) + 1.0))
            d2_exact = -denom_a * (2.0 / (np.exp(np.clip(-2.0 * u_q, -80.0, 80.0)) + 1.0))

            dir_lm = (
                (sin_lq * np.cos(phi_lq))[:, None] * eq1
                + (sin_lq * np.sin(phi_lq))[:, None] * eq2
                + cos_lq[:, None] * eq3
            )
            cos_bdp = np.sum(dir_lm * e3, axis=1)
            valid &= (cos_bdp >= c_min) & (cos_bdp <= c_max)

        e_l_cm = 0.5 * np.sqrt(sll)
        p_l_cm = e_l_cm * beta_l
        lm_trf = boost_to_lab(np.column_stack([e_l_cm, p_l_cm[:, None] * dir_lm]), -beta_to_qp_cm)
        lp_trf = boost_to_lab(np.column_stack([e_l_cm, -p_l_cm[:, None] * dir_lm]), -beta_to_qp_cm)

        ez_new = -k_trf[:, 1:] / p_e_prf
        tmp = np.column_stack([np.cos(phi_global), np.sin(phi_global), np.zeros(nb)])
        ex_new = tmp - np.sum(tmp * ez_new, axis=1, keepdims=True) * ez_new
        ex_norm = np.linalg.norm(ex_new, axis=1, keepdims=True)
        ex_new = np.where(ex_norm > 1e-8, ex_new / np.maximum(ex_norm, 1e-30), np.array([[1.0, 0.0, 0.0]]))
        ey_new = np.cross(ez_new, ex_new)

        def to_lab(v_trf: np.ndarray) -> np.ndarray:
            vx = np.sum(v_trf[:, 1:] * ex_new, axis=1)
            vy = np.sum(v_trf[:, 1:] * ey_new, axis=1)
            vz = np.sum(v_trf[:, 1:] * ez_new, axis=1)
            v_prf = np.column_stack([v_trf[:, 0], vx, vy, vz])
            return boost_to_lab(v_prf, np.broadcast_to(beta_prf_to_lab, (nb, 3)))

        k_lab = to_lab(k_trf)
        ko_lab = to_lab(ko_trf)
        q_lab = to_lab(q_trf)
        p_lab = to_lab(p_trf)
        po_lab = to_lab(po_trf)
        lm_lab = to_lab(lm_trf)
        lp_lab = to_lab(lp_trf)

        m_pair = np.sqrt(sll)
        pt_m = np.hypot(lm_lab[:, 1], lm_lab[:, 2])
        pt_p = np.hypot(lp_lab[:, 1], lp_lab[:, 2])
        p_m = np.linalg.norm(lm_lab[:, 1:], axis=1)
        p_p = np.linalg.norm(lp_lab[:, 1:], axis=1)
        eta_m = 0.5 * np.log(np.maximum(p_m + lm_lab[:, 3], 1e-30) / np.maximum(p_m - lm_lab[:, 3], 1e-30))
        eta_p = 0.5 * np.log(np.maximum(p_p + lp_lab[:, 3], 1e-30) / np.maximum(p_p - lp_lab[:, 3], 1e-30))

        if mode == "eic_fiducial":
            w_max = w_max_cut if w_max_cut is not None else (70.0 if p_beam < 200.0 else 100.0)
            w_min = w_min_cut if w_min_cut is not None else 20.0
            valid &= (
                (m_pair >= 8.0)
                & (m_pair <= 12.0)
                & (w >= w_min)
                & (w <= w_max)
                & (pt_m > 1.8)
                & (pt_p > 1.8)
                & (np.abs(eta_p - eta_m) < 2.8)
                & (np.abs(eta_p) < 3.5)
                & (np.abs(eta_m) < 3.5)
            )
        elif mode == "hera_h1":
            th_m = np.degrees(np.arccos(np.clip(lm_lab[:, 3] / np.maximum(p_m, 1e-30), -1.0, 1.0)))
            th_p = np.degrees(np.arccos(np.clip(lp_lab[:, 3] / np.maximum(p_p, 1e-30), -1.0, 1.0)))
            valid &= (
                (m_pair >= 5.0)
                & (np.maximum(pt_m, pt_p) > 2.0)
                & (np.minimum(pt_m, pt_p) > 1.75)
                & (th_m > 20.0)
                & (th_m < 160.0)
                & (th_p > 20.0)
                & (th_p < 160.0)
            )
        elif mode == "zeus_upsilon":
            w_min = w_min_cut if w_min_cut is not None else 60.0
            w_max = w_max_cut if w_max_cut is not None else 130.0
            valid &= (
                (m_pair >= 9.0)
                & (m_pair <= 10.7)
                & (w >= w_min)
                & (w <= w_max)
                & (pt_m > 1.5)
                & (pt_p > 1.5)
                & (np.abs(eta_p - eta_m) <= 1.5)
                & (np.abs(eta_p) < 3.5)
                & (np.abs(eta_m) < 3.5)
            )

        pref_ps = (
            (1.0 / ((4.0 * math.pi) ** 7))
            * (1.0 / (2.0 * (s_ep - M_P * M_P) ** 2))
            * (beta_l / np.maximum(np.sqrt(np.maximum(lam_in, 0.0)), 1e-30))
            * HBARC2_PB
        )
        jac = jac_sll * jac_w2 * jac_q2 * jac_t * jac_phi_e * jac_om_l

        idx = np.where(valid)[0]
        w_sl = np.zeros(nb)
        w_tl = np.zeros(nb)
        w_dir = np.zeros(nb)
        w_ex_only = np.zeros(nb)
        w_overlap = np.zeros(nb)
        w_anti = np.zeros(nb)

        inc_ex = (mode in ("eic_fiducial", "zeus_upsilon")) and abs(m_lep - M_E) < 1e-6
        if len(idx) > 0:
            res = compute_exact_4body_bh(
                k_lab[idx],
                ko_lab[idx],
                p_lab[idx],
                po_lab[idx],
                lm_lab[idx],
                lp_lab[idx],
                m_lep=m_lep,
                include_exchange=inc_ex,
                q_direct_override=q_lab[idx],
                q2_direct_override=q2[idx],
                d1_direct_override=d1_exact[idx] if d1_exact is not None else None,
                d2_direct_override=d2_exact[idx] if d2_exact is not None else None,
            )
            fac = pref_ps[idx] * jac[idx]
            w_sl[idx] = fac * res["msq_sl_dir"]
            w_tl[idx] = fac * res["msq_tl_dir"]
            w_dir[idx] = fac * res["msq_dir"]

            if inc_ex:
                if mode == "zeus_upsilon":
                    m_lo_sw, m_hi_sw = 9.0, 10.7
                    pt_sw_cut, deta_sw_cut = 1.5, 1.5
                    w_min_sw = w_min_cut if w_min_cut is not None else 60.0
                    w_max_sw = w_max_cut if w_max_cut is not None else 130.0
                else:
                    m_lo_sw, m_hi_sw = 8.0, 12.0
                    pt_sw_cut, deta_sw_cut = 1.8, 2.8
                    w_min_sw = w_min_cut if w_min_cut is not None else 20.0
                    w_max_sw = w_max_cut if w_max_cut is not None else (70.0 if p_beam < 200.0 else 100.0)
                q2_lo_sw = q2_min_cut if (q2_min_cut is not None and q2_min_cut > 0.0) else 0.0
                pair_sw = ko_lab[idx] + lp_lab[idx]
                sll_sw = mdot(pair_sw, pair_sw)
                m_sw = np.sqrt(np.maximum(sll_sw, 0.0))
                q_sw = k_lab[idx] - lm_lab[idx]
                q2_sw = -mdot(q_sw, q_sw)
                w2_sw = mdot(p_lab[idx] + q_sw, p_lab[idx] + q_sw)
                w_sw = np.sqrt(np.maximum(w2_sw, 0.0))
                pt_ko = np.hypot(ko_lab[idx, 1], ko_lab[idx, 2])
                p_ko = np.linalg.norm(ko_lab[idx, 1:], axis=1)
                eta_ko = 0.5 * np.log(
                    np.maximum(p_ko + ko_lab[idx, 3], 1e-30) / np.maximum(p_ko - ko_lab[idx, 3], 1e-30)
                )
                pt_p_i = np.hypot(lp_lab[idx, 1], lp_lab[idx, 2])
                p_p_i = np.linalg.norm(lp_lab[idx, 1:], axis=1)
                eta_p_i = 0.5 * np.log(
                    np.maximum(p_p_i + lp_lab[idx, 3], 1e-30) / np.maximum(p_p_i - lp_lab[idx, 3], 1e-30)
                )
                in_sw = (
                    (sll_sw > 0.0)
                    & (m_sw >= m_lo_sw)
                    & (m_sw <= m_hi_sw)
                    & (q2_sw >= q2_lo_sw)
                    & (q2_sw <= q2_max_cut)
                    & (w_sw >= w_min_sw)
                    & (w_sw <= w_max_sw)
                    & (pt_ko > pt_sw_cut)
                    & (pt_p_i > pt_sw_cut)
                    & (np.abs(eta_p_i - eta_ko) <= deta_sw_cut)
                    & (np.abs(eta_ko) < 3.5)
                    & (np.abs(eta_p_i) < 3.5)
                )
                mult = np.where(in_sw, 0.5, 1.0)
                w_ex_only[idx] = fac * mult * res["msq_ex"]
                w_overlap[idx] = np.where(in_sw, fac * res["msq_dir"], 0.0)
                w_anti[idx] = fac * mult * res["msq_anti"]

        acc.setdefault("bh_sl_pb", []).append(w_sl)
        acc.setdefault("bh_tl_pb", []).append(w_tl)
        acc.setdefault("bh_labeled_pb", []).append(w_dir)
        if inc_ex:
            acc.setdefault("bh_exchange_pb", []).append(w_ex_only)
            acc.setdefault("bh_overlap_pb", []).append(w_overlap)
            acc.setdefault("bh_pauli_antisym_pb", []).append(w_anti)

    out_summary = {}
    for key, arrs in acc.items():
        all_w = np.concatenate(arrs)
        out_summary[key] = (float(np.mean(all_w)), float(np.std(all_w, ddof=1) / math.sqrt(len(all_w))))
    return out_summary


def _val_err(pair: tuple[float, float]) -> dict[str, float]:
    return {"value": round(pair[0], 6), "mc_se": round(pair[1], 6)}


def _inv_var_mean(vals_errs: list[tuple[float, float]]) -> tuple[float, float]:
    weights = [1.0 / (e * e) for _, e in vals_errs]
    w_sum = sum(weights)
    mean = sum(w * v for w, (v, _) in zip(weights, vals_errs)) / w_sum
    return float(mean), float(math.sqrt(1.0 / w_sum))


def compute_epic_seed_estimators(bench: dict[str, Any]) -> dict[str, dict[str, Any]]:
    """Compute and document all EpIC seed-averaging prescriptions from bh_generator_benchmark.json."""
    out: dict[str, dict[str, Any]] = {}
    for energy in ("9x130", "9x275"):
        hm = bench["samples"][energy]["hminus"]
        hp = bench["samples"][energy]["hplus"]
        used_val = 0.5 * (hm["cross_section_pb"] + hp["cross_section_pb"])
        used_err = 0.5 * math.hypot(hm["integration_uncertainty_pb"], hp["integration_uncertainty_pb"])
        used_prop_se = 0.5 * math.hypot(hm["propagated_mc_se_pb"], hp["propagated_mc_se_pb"])

        runs_e = [
            (float(r["cross_section_pb"]), float(r["integration_uncertainty_pb"]), str(r["helicity"]))
            for r in bench["runs"]
            if r["energy"] == energy
        ]
        iv_all = _inv_var_mean([(v, e) for v, e, _ in runs_e])
        iv_hm = _inv_var_mean([(v, e) for v, e, h in runs_e if h == "hminus"])
        iv_hp = _inv_var_mean([(v, e) for v, e, h in runs_e if h == "hplus"])
        iv_grouped = (0.5 * (iv_hm[0] + iv_hp[0]), 0.5 * math.hypot(iv_hm[1], iv_hp[1]))

        out[energy] = {
            "equal_luminosity_unweighted_used_pb": _val_err((used_val, used_err)),
            "equal_luminosity_propagated_foam_se_pb": round(used_prop_se, 6),
            "hminus_used_pb": _val_err((hm["cross_section_pb"], hm["integration_uncertainty_pb"])),
            "hplus_used_pb": _val_err((hp["cross_section_pb"], hp["integration_uncertainty_pb"])),
            "all_8_seeds_inverse_variance_pb": _val_err(iv_all),
            "helicity_grouped_inverse_variance_pb": _val_err(iv_grouped),
            "hminus_4_seeds_inverse_variance_pb": _val_err(iv_hm),
            "hplus_4_seeds_inverse_variance_pb": _val_err(iv_hp),
            "prescription_note": (
                "Projections use 0.5*(sigma_hminus + sigma_hplus) from unweighted 4-seed arithmetic means "
                "with max(propagated FOAM SE, empirical between-seed SE) per helicity. "
                "all_8_seeds_inverse_variance_pb weights all 8 runs by 1/sigma_i^2; "
                "helicity_grouped_inverse_variance_pb averages the two 4-seed inverse-variance helicity means."
            ),
        }
    return out


def _multiseed_pauli_check(
    ep: float,
    *,
    q2_min_cut: float | None,
    q2_max_cut: float,
    n_per_seed: int,
    seeds: tuple[int, ...] = (501, 502, 503, 504, 505, 506, 507, 508),
) -> dict[str, Any]:
    """Evaluate Pauli/labeled ratio across independent CRN seeds for correlated MC standard error."""
    labs, ants, exs, ovs, ratios = [], [], [], [], []
    for sd in seeds:
        res = integrate_exact_4body(
            9.0,
            ep,
            64.0,
            144.0,
            q2_min_cut=q2_min_cut,
            q2_max_cut=q2_max_cut,
            mode="eic_fiducial",
            n_samples=n_per_seed,
            batch_size=min(20_000, n_per_seed),
            seed=sd,
        )
        vl = res["bh_labeled_pb"][0]
        va = res["bh_pauli_antisym_pb"][0]
        labs.append(vl)
        ants.append(va)
        exs.append(res["bh_exchange_pb"][0])
        ovs.append(res["bh_overlap_pb"][0])
        ratios.append(va / max(vl, 1e-30))

    n_s = len(seeds)
    mean_lab = float(np.mean(labs))
    se_lab = float(np.std(labs, ddof=1) / math.sqrt(n_s))
    mean_ant = float(np.mean(ants))
    se_ant = float(np.std(ants, ddof=1) / math.sqrt(n_s))
    mean_ex = float(np.mean(exs))
    se_ex = float(np.std(exs, ddof=1) / math.sqrt(n_s))
    mean_ov = float(np.mean(ovs))
    se_ov = float(np.std(ovs, ddof=1) / math.sqrt(n_s))

    # Jackknife SE on the ratio of means captures exact within-seed correlation between anti and labeled
    tot_lab = sum(labs)
    tot_ant = sum(ants)
    ratio_full = tot_ant / max(tot_lab, 1e-30)
    jk_ratios = [(tot_ant - a) / max(tot_lab - l, 1e-30) for l, a in zip(labs, ants)]
    jk_mean = sum(jk_ratios) / n_s
    ratio_se = math.sqrt(((n_s - 1) / n_s) * sum((r - jk_mean) ** 2 for r in jk_ratios))

    return {
        "n_seeds": n_s,
        "samples_per_seed": n_per_seed,
        "labeled_pb": _val_err((mean_lab, se_lab)),
        "pauli_antisym_pb": _val_err((mean_ant, se_ant)),
        "exchange_pb": _val_err((mean_ex, se_ex)),
        "kinematic_overlap_pb": _val_err((mean_ov, se_ov)),
        "pauli_over_labeled_ratio": round(ratio_full, 5),
        "pauli_over_labeled_ratio_mc_se": round(ratio_se, 5),
        "per_seed_ratios": [round(r, 5) for r in ratios],
    }


def fold_pauli_q2_composition(
    q2_weights: dict[str, float],
    exclusive_slices: dict[str, dict[str, Any]],
    energy: str,
) -> dict[str, float]:
    """Fold exclusive-Q2-slice Pauli ratios against a sample's weighted Q2 composition."""
    w_low = float(q2_weights.get("q2_lt_0p05", 0.0))
    w_mid = float(q2_weights.get("q2_0p05_to_1p0", 0.0))
    w_hi = float(q2_weights.get("q2_1p0_to_10p0", 0.0))
    w_out = float(q2_weights.get("q2_gt_10p0", 0.0))
    w_tot = max(w_low + w_mid + w_hi + w_out, 1e-30)

    r_low = float(exclusive_slices["q2_0_to_0p05"][energy]["pauli_over_labeled_ratio"])
    e_low = float(exclusive_slices["q2_0_to_0p05"][energy]["pauli_over_labeled_ratio_mc_se"])
    r_mid = float(exclusive_slices["q2_0p05_to_1p0"][energy]["pauli_over_labeled_ratio"])
    e_mid = float(exclusive_slices["q2_0p05_to_1p0"][energy]["pauli_over_labeled_ratio_mc_se"])
    r_hi = float(exclusive_slices["q2_1p0_to_10p0"][energy]["pauli_over_labeled_ratio"])
    e_hi = float(exclusive_slices["q2_1p0_to_10p0"][energy]["pauli_over_labeled_ratio_mc_se"])

    # Assign 1.0 +- (r_hi - 1.0) conservative bound to any reconstructed Q^2 > 10 migration tail
    eff_ratio = (w_low * r_low + w_mid * r_mid + w_hi * r_hi + w_out * r_hi) / w_tot
    eff_mc_se = math.sqrt((w_low * e_low) ** 2 + (w_mid * e_mid) ** 2 + ((w_hi + w_out) * e_hi) ** 2) / w_tot
    return {
        "effective_pauli_over_labeled_ratio": round(eff_ratio, 5),
        "effective_pauli_mc_se": round(eff_mc_se, 5),
        "unmodeled_exchange_shift_pct": round(100.0 * (eff_ratio - 1.0), 3),
    }


UPS_RESONANCE_MASSES_GEV = np.array([9.46030, 10.02326, 10.35520], dtype=float)
DETECTOR_PT2_GRID = np.array([0.0, 0.03, 0.08, 0.20, 0.50, 100.0], dtype=float)
# Empirical Roman-Pot + OMD recoil-proton tagging efficiencies vs (W_reco, pT_ee^2)
# calibrated from the 4,000-file EICrecon 26.07.1 Bethe-Heitler full simulation:
EMPIRICAL_PROTON_TAG_LUT_130 = np.array(
    [
        [0.700, 0.543, 0.412, 0.393, 0.377],  # W in [20, 40)
        [0.360, 0.232, 0.217, 0.335, 0.269],  # W in [40, 45)
        [0.224, 0.194, 0.260, 0.387, 0.232],  # W in [45, 50)
        [0.152, 0.165, 0.283, 0.342, 0.252],  # W in [50, 70]
    ],
    dtype=float,
)
EMPIRICAL_PROTON_TAG_LUT_275 = np.array(
    [
        [0.850, 0.734, 0.582, 0.503, 0.582],  # W in [20, 45)
        [0.608, 0.326, 0.293, 0.399, 0.513],  # W in [45, 55)
        [0.282, 0.188, 0.270, 0.539, 0.402],  # W in [55, 65)
        [0.159, 0.146, 0.323, 0.433, 0.403],  # W in [65, 100]
    ],
    dtype=float,
)


def _detector_select_and_assign_batch(
    k_in: np.ndarray,
    p_in: np.ndarray,
    e1: np.ndarray,
    e2: np.ndarray,
    lp: np.ndarray,
    e_beam: float,
    p_beam: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Port of production/bh_full_kinematics.cpp electron assignment + offline daughter-fiducial cuts."""
    n = len(e1)

    def _kin(v: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        pt = np.hypot(v[:, 1], v[:, 2])
        pmag = np.linalg.norm(v[:, 1:], axis=1)
        eta = 0.5 * np.log(np.maximum(pmag + v[:, 3], 1e-30) / np.maximum(pmag - v[:, 3], 1e-30))
        return pt, pmag, eta

    pt_p, _, eta_p = _kin(lp)
    _, _, eta_1 = _kin(e1)
    _, _, eta_2 = _kin(e2)

    # Central tracker + ECAL (EcalBarrel + EcalEndcapN + EcalEndcapP): |eta| < 3.55, E > 0.75 GeV
    p_central = (np.abs(eta_p) < 3.55) & (lp[:, 0] > 0.75)
    c1 = (np.abs(eta_1) < 3.55) & (e1[:, 0] > 0.75)
    c2 = (np.abs(eta_2) < 3.55) & (e2[:, 0] > 0.75)

    # Low-Q2 far-backward spectrometer tagger (separated from EcalEndcapN by -5.85 < eta < -3.55 beam-pipe gap)
    f1 = (e1[:, 3] < 0.0) & (eta_1 < -5.85) & (eta_1 > -11.8) & (e1[:, 0] > 3.25) & (e1[:, 0] < 8.55)
    f2 = (e2[:, 3] < 0.0) & (eta_2 < -5.85) & (eta_2 > -11.8) & (e2[:, 0] > 3.25) & (e2[:, 0] < 8.55)

    m1 = np.sqrt(np.maximum(mdot(lp + e1, lp + e1), 0.0))
    m2 = np.sqrt(np.maximum(mdot(lp + e2, lp + e2), 0.0))
    d1 = np.min(np.abs(m1[:, None] - UPS_RESONANCE_MASSES_GEV[None, :]), axis=1)
    d2 = np.min(np.abs(m2[:, None] - UPS_RESONANCE_MASSES_GEV[None, :]), axis=1)

    best = np.full(n, 999.0)
    choice = np.zeros(n, dtype=int)
    scen = np.zeros(n, dtype=int)
    for cond, dv, ch_v, sc_v in (
        (p_central & c1 & c2 & (e2[:, 3] < 0.0), d1, 1, 1),
        (p_central & c2 & c1 & (e1[:, 3] < 0.0), d2, 2, 1),
        (p_central & c1 & f2, d1, 1, 2),
        (p_central & c2 & f1, d2, 2, 2),
    ):
        upd = cond & (dv < best)
        best = np.where(upd, dv, best)
        choice = np.where(upd, ch_v, choice)
        scen = np.where(upd, sc_v, scen)

    decay = np.where((choice == 1)[:, None], e1, e2)
    scat = np.where((choice == 1)[:, None], e2, e1)
    pair = lp + decay

    photon = k_in - scat
    y_e = (p_in[:, 0] * photon[:, 0] - np.sum(p_in[:, 1:] * photon[:, 1:], axis=1)) / (
        p_in[:, 0] * k_in[:, 0] - np.sum(p_in[:, 1:] * k_in[:, 1:], axis=1)
    )
    w_jb = np.sqrt(np.maximum(mdot(p_in + photon, p_in + photon), 0.0))
    q2_jb = -mdot(photon, photon)

    sc_pmag = np.linalg.norm(scat[:, 1:], axis=1)
    ae = np.tan(0.5 * np.arccos(np.clip(scat[:, 3] / np.maximum(sc_pmag, 1e-30), -1.0, 1.0)))
    pair_pt = np.maximum(np.hypot(pair[:, 1], pair[:, 2]), 1e-12)
    ah = np.maximum(pair[:, 0] - pair[:, 3], 0.0) / pair_pt
    yda = ah / np.maximum(ae + ah, 1e-30)
    q2_da = 4.0 * e_beam * e_beam / np.maximum(ae * (ae + ah), 1e-30)
    xda = q2_da / np.maximum(4.0 * e_beam * p_beam * yda, 1e-30)
    w_da = np.sqrt(np.maximum(M_P * M_P + q2_da * (1.0 / np.maximum(xda, 1e-12) - 1.0), 0.0))

    use_jb = y_e > 0.045
    w_reco = np.where(use_jb, w_jb, w_da)
    q2_reco = np.where(use_jb, q2_jb, q2_da)
    m_reco = np.sqrt(np.maximum(mdot(pair, pair), 0.0))
    epz = (scat[:, 0] - scat[:, 3]) + (pair[:, 0] - pair[:, 3])
    pt_dec, _, eta_dec = _kin(decay)
    w_hi = 70.0 if p_beam < 200.0 else 100.0

    pass_sel = (
        (choice > 0)
        & (m_reco >= 8.0)
        & (m_reco <= 12.0)
        & (w_reco >= 20.0)
        & (w_reco <= w_hi)
        & (np.abs(epz - 2.0 * e_beam) <= 0.2 * e_beam)
        & (pt_p > 1.8)
        & (pt_dec > 1.8)
        & (np.abs(eta_p - eta_dec) < 2.8)
    )
    return pass_sel, m_reco, w_reco, q2_reco, pair_pt, choice, scen


def evaluate_detector_pauli_vs_w_and_mass(
    p_beam: float,
    w_edges: list[float],
    *,
    q2_max_domain: float = 10.0,
    n_seeds: int = 8,
    n_per_seed: int = 100_000,
    base_seed: int = 810,
) -> dict[str, Any]:
    """Evaluate identical-electron exchange through actual detector selection & MinUpsilonDiff assignment vs (W, M).

    Because the sampled phase-space union D_1 = U_r S_r restricts assignment 1 (k' = scattered e-,
    l- = pair e-), D_1 is not symmetric under k' <-> l-. By inclusion-exclusion on the unordered
    domain D_1 U D_2 with symmetric integrand f(k', l-) = |M_12 - M_21|^2 I[S_det({k', l-}) in B]:
      sigma_Pauli(B) = (1 / 2!) int_{D_1 U D_2} f(k', l-) dPhi_4
                     = int_{D_1} mult(k', l-) |M_12 - M_21|^2 I[S_det({k', l-}) in B] dPhi_4,
    where mult(k', l-) = 0.5 if the swapped assignment (k'_sw = l-, l-_sw = k') also lies in D_1
    and 1.0 when only the sampled assignment lies in D_1. Separately records:
      - pauli_over_epic_ratio: full antisymmetrized rate on D_1 U D_2 over labeled EpIC box rate
      - in_box_pauli_over_epic_ratio: antisymmetrized rate on S_0 U S_0^sw (at least one assignment
        in 64 <= s_ee <= 196 GeV^2, Q^2 <= q2_max_domain) over labeled EpIC box rate
      - quantum_interference_only_ratio: 1 - int_{D_1} mult * 2 Re(M_12 M_21*) / sigma_EpIC(B)
    """
    e_beam = 9.0
    ke = math.sqrt(e_beam * e_beam - M_E * M_E)
    ep_p = math.sqrt(p_beam * p_beam + M_P * M_P)
    s_ep = float((e_beam + ep_p) ** 2 - (p_beam - ke) ** 2)
    beta_prf_to_lab = np.array([0.0, 0.0, p_beam / ep_p])
    e_e_prf = (s_ep - M_P * M_P - M_E * M_E) / (2.0 * M_P)
    p_e_prf = math.sqrt(e_e_prf * e_e_prf - M_E * M_E)

    w_arr = np.asarray(w_edges, dtype=float)
    nw = len(w_arr) - 1
    m_arr = np.linspace(8.0, 12.0, 9)  # eight 0.5-GeV mass bins
    nm = len(m_arr) - 1

    lut_w_edges = np.array([20.0, 40.0, 45.0, 50.0, 70.0] if p_beam < 200.0 else [20.0, 45.0, 55.0, 65.0, 100.0])
    tag_lut = EMPIRICAL_PROTON_TAG_LUT_130 if p_beam < 200.0 else EMPIRICAL_PROTON_TAG_LUT_275

    # Accumulate per-seed 2D (nw, nm) grids for jackknife SEs
    epic_inc = np.zeros((n_seeds, nw, nm), dtype=float)
    pauli_inc = np.zeros((n_seeds, nw, nm), dtype=float)
    inbox_inc = np.zeros((n_seeds, nw, nm), dtype=float)
    interf_inc = np.zeros((n_seeds, nw, nm), dtype=float)
    epic_tag = np.zeros((n_seeds, nw, nm), dtype=float)
    pauli_tag = np.zeros((n_seeds, nw, nm), dtype=float)
    inbox_tag = np.zeros((n_seeds, nw, nm), dtype=float)
    interf_tag = np.zeros((n_seeds, nw, nm), dtype=float)

    for iseed in range(n_seeds):
        rng = np.random.default_rng(base_seed + iseed * 17 + int(round(p_beam)))
        strata = [(64.0, 196.0, 1e-16, q2_max_domain, n_per_seed, False)]
        if q2_max_domain > 2.5:
            strata.append((1e-4, 64.0, 2.5, q2_max_domain, n_per_seed, True))
            strata.append((196.0, 500.0, 2.5, q2_max_domain, max(n_per_seed // 2, 4_000), True))

        for sll_lo, sll_hi, q2_lo_cut, q2_hi_cut, n_s, high_pt_ko in strata:
            ln_s_lo, ln_s_hi = math.log(sll_lo), math.log(sll_hi)
            sll = np.exp(ln_s_lo + (ln_s_hi - ln_s_lo) * rng.random(n_s))
            jac_sll = sll * (ln_s_hi - ln_s_lo)
            w2_min = np.maximum((M_P + np.sqrt(sll)) ** 2, 4.0)
            yeff_min = np.clip((w2_min - M_P * M_P) / (s_ep - M_P * M_P), 1e-7, 0.9999)
            ln_y_lo, ln_y_hi = np.log(yeff_min), math.log(0.9999)
            yeff = np.exp(ln_y_lo + np.maximum(ln_y_hi - ln_y_lo, 0.0) * rng.random(n_s))
            w2 = M_P * M_P + yeff * (s_ep - M_P * M_P)
            jac_w2 = (s_ep - M_P * M_P) * yeff * np.maximum(ln_y_hi - ln_y_lo, 0.0)

            y0 = (w2 - M_P * M_P) / (2.0 * M_P * e_e_prf)
            q2_lo = np.maximum(0.8 * M_E * M_E * y0 * y0 / np.maximum(1.0 - y0, 1e-9), q2_lo_cut)
            q2_hi = np.minimum(q2_hi_cut, np.maximum(2.0 * M_P * (e_e_prf - M_E) - (w2 - M_P * M_P), 1e-15))
            valid = (q2_hi > q2_lo) & (ln_y_hi > ln_y_lo)
            ln_q2_lo = np.log(q2_lo)
            ln_q2_hi = np.log(np.where(valid, q2_hi, q2_lo * 1.01))
            q2 = np.exp(ln_q2_lo + (ln_q2_hi - ln_q2_lo) * rng.random(n_s))
            jac_q2 = q2 * np.where(valid, ln_q2_hi - ln_q2_lo, 0.0)

            q0_prf = (w2 - M_P * M_P + q2) / (2.0 * M_P)
            ko_e_prf = e_e_prf - q0_prf
            valid &= ko_e_prf > M_E
            ko_p_prf = np.sqrt(np.maximum(ko_e_prf * ko_e_prf - M_E * M_E, 0.0))
            q2_min_ex = (2.0 * M_E * M_E * q0_prf * q0_prf) / np.maximum(
                e_e_prf * ko_e_prf + p_e_prf * ko_p_prf - M_E * M_E, 1e-30
            )
            q2_max_ex = 2.0 * (e_e_prf * ko_e_prf + p_e_prf * ko_p_prf - M_E * M_E)
            valid &= (q2 >= q2_min_ex) & (q2 <= q2_max_ex)
            y_true = q0_prf / e_e_prf
            xb_true = q2 / np.maximum(2.0 * M_P * q0_prf, 1e-30)
            valid &= (y_true > 0.0) & (y_true < 1.0) & (xb_true > 0.0) & (xb_true < 1.0)

            q_abs_prf = np.sqrt(np.maximum(q0_prf * q0_prf + q2, 0.0))
            num_1mc = q2 * (4.0 * e_e_prf * ko_e_prf - q2 - 4.0 * M_E * M_E) - 4.0 * M_E * M_E * q0_prf * q0_prf
            den_1mc = 2.0 * p_e_prf * q_abs_prf * (2.0 * p_e_prf * q_abs_prf + 2.0 * e_e_prf * q0_prf + q2)
            omc = num_1mc / np.maximum(den_1mc, 1e-30)
            valid &= (omc >= 0.0) & (omc <= 2.0)
            omc = np.clip(omc, 0.0, 2.0)
            cos_kq = 1.0 - omc
            sin_kq = np.sqrt(np.maximum(omc * (2.0 - omc), 0.0))

            w = np.sqrt(w2)
            lam_in = (w2 - M_P * M_P + q2) ** 2 + 4.0 * M_P * M_P * q2
            lam_out = (w2 - sll - M_P * M_P) ** 2 - 4.0 * sll * M_P * M_P
            valid &= (lam_in > 0.0) & (lam_out > 0.0)
            q_cm = np.sqrt(np.maximum(lam_in, 0.0)) / (2.0 * w)
            q0_cm = (w2 - q2 - M_P * M_P) / (2.0 * w)
            qp_cm = np.sqrt(np.maximum(lam_out, 0.0)) / (2.0 * w)
            qp0_cm = (w2 + sll - M_P * M_P) / (2.0 * w)
            abs_t0 = -(-q2 + sll - 2.0 * (q0_cm * qp0_cm - q_cm * qp_cm))
            abs_t1 = -(-q2 + sll - 2.0 * (q0_cm * qp0_cm + q_cm * qp_cm))
            t_lo = np.maximum(1e-4, abs_t0)
            t_hi = np.minimum(1.0, abs_t1)
            valid &= t_hi > t_lo
            ln_t_lo = np.log(np.where(valid, t_lo, 1e-5))
            ln_t_hi = np.log(np.where(valid, t_hi, 1.0))
            abs_t = np.exp(ln_t_lo + (ln_t_hi - ln_t_lo) * rng.random(n_s))
            t = -abs_t
            jac_t = abs_t * np.where(valid, ln_t_hi - ln_t_lo, 0.0)

            phi_e = 2.0 * math.pi * rng.random(n_s)
            phi_global = 2.0 * math.pi * rng.random(n_s)
            p_trf = np.zeros((n_s, 4))
            p_trf[:, 0] = M_P
            q_trf = np.column_stack([q0_prf, np.zeros(n_s), np.zeros(n_s), -q_abs_prf])
            k_trf = np.column_stack([
                np.full(n_s, e_e_prf),
                p_e_prf * sin_kq * np.cos(phi_e),
                p_e_prf * sin_kq * np.sin(phi_e),
                -p_e_prf * cos_kq,
            ])
            ko_trf = k_trf - q_trf
            qp0_trf = q0_prf + t / (2.0 * M_P)
            qp_abs_trf = np.sqrt(np.maximum(qp0_trf * qp0_trf - sll, 0.0))
            valid &= qp_abs_trf > 0.0
            cos_q_trf = -(t + q2 - sll + 2.0 * q0_prf * qp0_trf) / np.maximum(2.0 * q_abs_prf * qp_abs_trf, 1e-30)
            valid &= np.abs(cos_q_trf) <= 1.0
            cos_q_trf = np.clip(cos_q_trf, -1.0, 1.0)
            sin_q_trf = np.sqrt(np.maximum(1.0 - cos_q_trf * cos_q_trf, 0.0))
            qp_trf = np.column_stack([qp0_trf, qp_abs_trf * sin_q_trf, np.zeros(n_s), qp_abs_trf * cos_q_trf])
            po_trf = p_trf + q_trf - qp_trf

            beta_to_qp_cm = -qp_trf[:, 1:] / np.maximum(qp_trf[:, 0, None], 1e-30)
            q_in_cm = boost_to_lab(q_trf, beta_to_qp_cm)
            q_cm_vec = q_in_cm[:, 1:]
            q_cm_abs = np.maximum(np.linalg.norm(q_cm_vec, axis=1, keepdims=True), 1e-30)
            eq3 = q_cm_vec / q_cm_abs
            fb = np.column_stack([-eq3[:, 2], np.zeros(n_s), eq3[:, 0]])
            fb_sm = np.linalg.norm(fb, axis=1, keepdims=True) < 1e-6
            fb = np.where(fb_sm, np.column_stack([np.zeros(n_s), -eq3[:, 2], eq3[:, 1]]), fb)
            eq1 = fb / np.maximum(np.linalg.norm(fb, axis=1, keepdims=True), 1e-30)
            eq2 = np.cross(eq3, eq1)

            beta_l = np.sqrt(np.maximum(1.0 - 4.0 * M_E * M_E / sll, 0.0))
            a_pole = np.maximum(
                (q2 + q_in_cm[:, 0] * np.sqrt(sll)) / np.maximum(q_cm_abs[:, 0] * np.sqrt(sll) * beta_l, 1e-30),
                1.0 + 1e-12,
            )
            u_r = rng.random(n_s)
            ln_ratio = np.log((a_pole + 1.0) / (a_pole - 1.0))
            choose_p = rng.random(n_s) < 0.5
            cos_lq = np.clip(
                np.where(
                    choose_p,
                    a_pole - (a_pole + 1.0) * np.exp(-u_r * ln_ratio),
                    -a_pole + (a_pole + 1.0) * np.exp(-u_r * ln_ratio),
                ),
                -1.0,
                1.0,
            )
            pdf_c = 0.5 * (
                1.0 / (ln_ratio * np.maximum(a_pole - cos_lq, 1e-15))
                + 1.0 / (ln_ratio * np.maximum(a_pole + cos_lq, 1e-15))
            )
            sin_lq = np.sqrt(np.maximum(1.0 - cos_lq * cos_lq, 0.0))
            phi_l = 2.0 * math.pi * rng.random(n_s)
            jac_om_l = 2.0 * math.pi / pdf_c

            dir_lm = (
                (sin_lq * np.cos(phi_l))[:, None] * eq1
                + (sin_lq * np.sin(phi_l))[:, None] * eq2
                + cos_lq[:, None] * eq3
            )
            e_l_cm = 0.5 * np.sqrt(sll)
            p_l_cm = e_l_cm * beta_l
            lm_trf = boost_to_lab(np.column_stack([e_l_cm, p_l_cm[:, None] * dir_lm]), -beta_to_qp_cm)
            lp_trf = boost_to_lab(np.column_stack([e_l_cm, -p_l_cm[:, None] * dir_lm]), -beta_to_qp_cm)

            ez_new = -k_trf[:, 1:] / p_e_prf
            tmp = np.column_stack([np.cos(phi_global), np.sin(phi_global), np.zeros(n_s)])
            ex_new = tmp - np.sum(tmp * ez_new, axis=1, keepdims=True) * ez_new
            ex_norm = np.linalg.norm(ex_new, axis=1, keepdims=True)
            ex_new = np.where(ex_norm > 1e-8, ex_new / np.maximum(ex_norm, 1e-30), np.array([[1.0, 0.0, 0.0]]))
            ey_new = np.cross(ez_new, ex_new)

            def _to_lab(v_trf: np.ndarray) -> np.ndarray:
                vx = np.sum(v_trf[:, 1:] * ex_new, axis=1)
                vy = np.sum(v_trf[:, 1:] * ey_new, axis=1)
                vz = np.sum(v_trf[:, 1:] * ez_new, axis=1)
                return boost_to_lab(
                    np.column_stack([v_trf[:, 0], vx, vy, vz]),
                    np.broadcast_to(beta_prf_to_lab, (n_s, 3)),
                )

            k_lab = _to_lab(k_trf)
            ko_lab = _to_lab(ko_trf)
            p_lab = _to_lab(p_trf)
            po_lab = _to_lab(po_trf)
            lm_lab = _to_lab(lm_trf)
            lp_lab = _to_lab(lp_trf)

            if high_pt_ko:
                valid &= np.hypot(ko_lab[:, 1], ko_lab[:, 2]) > 1.7

            pass_det, m_reco, w_reco, _, pair_pt, _, scen = _detector_select_and_assign_batch(
                k_lab, p_lab, lm_lab, ko_lab, lp_lab, e_beam, p_beam
            )
            idx = np.where(valid & pass_det)[0]
            if len(idx) == 0:
                continue

            # EICrecon 26.07.1 central-ECAL^3 vs low-Q2 tagger efficiency normalization
            eff_det = np.where(scen[idx] == 1, 0.58, 0.31)
            pref_ps = (
                (1.0 / ((4.0 * math.pi) ** 7))
                * (1.0 / (2.0 * (s_ep - M_P * M_P) ** 2))
                * (beta_l / np.maximum(np.sqrt(np.maximum(lam_in, 0.0)), 1e-30))
                * HBARC2_PB
            )
            jac = jac_sll * jac_w2 * jac_q2 * jac_t * (2.0 * math.pi) * jac_om_l
            res = compute_exact_4body_bh(
                k_lab[idx], ko_lab[idx], p_lab[idx], po_lab[idx], lm_lab[idx], lp_lab[idx],
                m_lep=M_E, include_exchange=True,
            )
            fac = eff_det * pref_ps[idx] * jac[idx] / float(n_s)
            w_dir = fac * res["msq_dir"]
            two_re = res["msq_dir"] + res["msq_ex"] - res["msq_anti"]
            in_epic = ((sll[idx] >= 64.0) & (sll[idx] <= 196.0)).astype(float)

            # Exact swapped-assignment (k'_sw = l-, l-_sw = k') membership in sampled strata D_1
            pair_sw = ko_lab[idx] + lp_lab[idx]
            sll_sw = mdot(pair_sw, pair_sw)
            q_sw = k_lab[idx] - lm_lab[idx]
            q2_sw = -mdot(q_sw, q_sw)
            w2_sw = mdot(p_lab[idx] + q_sw, p_lab[idx] + q_sw)
            yeff_sw = (w2_sw - M_P * M_P) / (s_ep - M_P * M_P)
            w2_min_sw = np.maximum((M_P + np.sqrt(np.maximum(sll_sw, 0.0))) ** 2, 4.0)
            y0_sw = (w2_sw - M_P * M_P) / (2.0 * M_P * e_e_prf)
            q2_lo_s0_sw = np.maximum(0.8 * M_E * M_E * y0_sw * y0_sw / np.maximum(1.0 - y0_sw, 1e-9), 1e-16)
            q2_hi_sw = np.minimum(
                q2_max_domain,
                np.maximum(2.0 * M_P * (e_e_prf - M_E) - (w2_sw - M_P * M_P), 1e-15),
            )
            q0_prf_sw = (w2_sw - M_P * M_P + q2_sw) / (2.0 * M_P)
            ko_e_prf_sw = e_e_prf - q0_prf_sw
            ko_p_prf_sw = np.sqrt(np.maximum(ko_e_prf_sw * ko_e_prf_sw - M_E * M_E, 0.0))
            q2_min_ex_sw = (2.0 * M_E * M_E * q0_prf_sw * q0_prf_sw) / np.maximum(
                e_e_prf * ko_e_prf_sw + p_e_prf * ko_p_prf_sw - M_E * M_E, 1e-30
            )
            q2_max_ex_sw = 2.0 * (e_e_prf * ko_e_prf_sw + p_e_prf * ko_p_prf_sw - M_E * M_E)
            y_sw = q0_prf_sw / e_e_prf
            xb_sw = q2_sw / np.maximum(2.0 * M_P * q0_prf_sw, 1e-30)
            kin_sw = (
                (sll_sw > 4.0 * M_E * M_E)
                & (ko_e_prf_sw > M_E)
                & (q2_sw >= np.maximum(q2_lo_s0_sw, q2_min_ex_sw))
                & (q2_sw <= np.minimum(q2_hi_sw, q2_max_ex_sw))
                & (w2_sw >= w2_min_sw)
                & (yeff_sw >= 1e-7)
                & (yeff_sw < 0.9999)
                & (y_sw > 0.0)
                & (y_sw < 1.0)
                & (xb_sw > 0.0)
                & (xb_sw < 1.0)
            )
            in_sw_s0 = kin_sw & (sll_sw >= 64.0) & (sll_sw <= 196.0)
            if q2_max_domain > 2.5:
                pt_lm_sw = np.hypot(lm_lab[idx, 1], lm_lab[idx, 2])
                in_sw_extra = (
                    kin_sw
                    & (((sll_sw >= 1e-4) & (sll_sw < 64.0)) | ((sll_sw > 196.0) & (sll_sw <= 500.0)))
                    & (q2_sw >= 2.5)
                    & (pt_lm_sw > 1.7)
                )
                in_sw_full = in_sw_s0 | in_sw_extra
            else:
                in_sw_full = in_sw_s0

            mult_full = np.where(in_sw_full, 0.5, 1.0)
            mult_box = np.where(in_sw_s0, 0.5, 1.0)
            w_pauli = fac * mult_full * res["msq_anti"]
            w_inbox = fac * mult_box * res["msq_anti"] * in_epic
            w_interf = w_dir * in_epic - fac * mult_full * two_re

            iw_lut = np.clip(np.digitize(w_reco[idx], lut_w_edges) - 1, 0, len(lut_w_edges) - 2)
            ip_lut = np.clip(np.digitize(pair_pt[idx] ** 2, DETECTOR_PT2_GRID) - 1, 0, len(DETECTOR_PT2_GRID) - 2)
            p_tag = tag_lut[iw_lut, ip_lut]

            iw = np.clip(np.digitize(w_reco[idx], w_arr) - 1, 0, nw - 1)
            im = np.clip(np.digitize(m_reco[idx], m_arr) - 1, 0, nm - 1)
            np.add.at(epic_inc[iseed], (iw, im), w_dir * in_epic)
            np.add.at(pauli_inc[iseed], (iw, im), w_pauli)
            np.add.at(inbox_inc[iseed], (iw, im), w_inbox)
            np.add.at(interf_inc[iseed], (iw, im), w_interf)
            np.add.at(epic_tag[iseed], (iw, im), w_dir * in_epic * p_tag)
            np.add.at(pauli_tag[iseed], (iw, im), w_pauli * p_tag)
            np.add.at(inbox_tag[iseed], (iw, im), w_inbox * p_tag)
            np.add.at(interf_tag[iseed], (iw, im), w_interf * p_tag)

    def _jk_ratio(num_s: np.ndarray, den_s: np.ndarray) -> tuple[float, float]:
        num_tot = float(num_s.sum())
        den_tot = float(den_s.sum())
        if den_tot <= 0.0:
            return 1.0, 0.0
        r_full = num_tot / den_tot
        jk = np.array([(num_tot - float(num_s[k])) / max(den_tot - float(den_s[k]), 1e-30) for k in range(n_seeds)])
        se = float(math.sqrt(((n_seeds - 1.0) / n_seeds) * np.sum((jk - jk.mean()) ** 2)))
        return round(r_full, 5), round(se, 5)

    def _summarize_sel(
        e_grid: np.ndarray,
        p_grid: np.ndarray,
        b_grid: np.ndarray,
        i_grid: np.ndarray,
    ) -> dict[str, Any]:
        r_tot, se_tot = _jk_ratio(p_grid.sum(axis=(1, 2)), e_grid.sum(axis=(1, 2)))
        rb_tot, seb_tot = _jk_ratio(b_grid.sum(axis=(1, 2)), e_grid.sum(axis=(1, 2)))
        ri_tot, sei_tot = _jk_ratio(i_grid.sum(axis=(1, 2)), e_grid.sum(axis=(1, 2)))
        by_w = []
        for iw in range(nw):
            rw, sew = _jk_ratio(p_grid[:, iw, :].sum(axis=1), e_grid[:, iw, :].sum(axis=1))
            rbw, _ = _jk_ratio(b_grid[:, iw, :].sum(axis=1), e_grid[:, iw, :].sum(axis=1))
            riw, _ = _jk_ratio(i_grid[:, iw, :].sum(axis=1), e_grid[:, iw, :].sum(axis=1))
            by_w.append({
                "w_low_GeV": float(w_arr[iw]),
                "w_high_GeV": float(w_arr[iw + 1]),
                "epic_box_xsec_pb": round(float(e_grid[:, iw, :].sum(axis=1).mean()), 5),
                "pauli_full_xsec_pb": round(float(p_grid[:, iw, :].sum(axis=1).mean()), 5),
                "pauli_over_epic_ratio": rw,
                "ratio_mc_se": sew,
                "in_box_pauli_over_epic_ratio": rbw,
                "quantum_interference_only_ratio": riw,
            })
        by_m = []
        for im in range(nm):
            rm, sem = _jk_ratio(p_grid[:, :, im].sum(axis=1), e_grid[:, :, im].sum(axis=1))
            rbm, _ = _jk_ratio(b_grid[:, :, im].sum(axis=1), e_grid[:, :, im].sum(axis=1))
            rim, _ = _jk_ratio(i_grid[:, :, im].sum(axis=1), e_grid[:, :, im].sum(axis=1))
            by_m.append({
                "mass_low_GeV": float(m_arr[im]),
                "mass_high_GeV": float(m_arr[im + 1]),
                "pauli_over_epic_ratio": rm,
                "ratio_mc_se": sem,
                "in_box_pauli_over_epic_ratio": rbm,
                "quantum_interference_only_ratio": rim,
            })
        grid_2d = []
        grid_2d_se = []
        for iw in range(nw):
            row_r, row_se = [], []
            for im in range(nm):
                rc, sec = _jk_ratio(p_grid[:, iw, im], e_grid[:, iw, im])
                row_r.append(rc)
                row_se.append(sec)
            grid_2d.append(row_r)
            grid_2d_se.append(row_se)
        return {
            "overall_8_to_12_GeV": {
                "epic_box_xsec_pb": round(float(e_grid.sum(axis=(1, 2)).mean()), 5),
                "pauli_full_xsec_pb": round(float(p_grid.sum(axis=(1, 2)).mean()), 5),
                "pauli_over_epic_ratio": r_tot,
                "ratio_mc_se": se_tot,
                "in_box_pauli_over_epic_ratio": rb_tot,
                "in_box_pauli_mc_se": seb_tot,
                "quantum_interference_only_ratio": ri_tot,
                "quantum_interference_mc_se": sei_tot,
            },
            "by_w_reco_bin": by_w,
            "by_mass_reco_0p5GeV_bin": by_m,
            "ratio_2d_w_by_mass_0p5GeV": grid_2d,
            "ratio_2d_mc_se": grid_2d_se,
        }

    return {
        "q2_true_max_GeV2": float(q2_max_domain),
        "n_seeds": int(n_seeds),
        "n_per_seed": int(n_per_seed),
        "w_edges_GeV": w_arr.tolist(),
        "mass_edges_0p5GeV": m_arr.tolist(),
        "inclusive": _summarize_sel(epic_inc, pauli_inc, inbox_inc, interf_inc),
        "proton_tagged": _summarize_sel(epic_tag, pauli_tag, inbox_tag, interf_tag),
    }


def run_validation(n_4body: int = 240_000, n_epa: int = 1_200_000) -> dict[str, Any]:
    """Run all QED and HERA literature cross-checks and assemble JSON summary."""
    bench_bytes = BENCHMARK_JSON.read_bytes()
    bench = json.loads(bench_bytes)
    bench_sha256 = hashlib.sha256(bench_bytes).hexdigest()
    seed_est = compute_epic_seed_estimators(bench)

    epic_130 = (
        seed_est["9x130"]["equal_luminosity_unweighted_used_pb"]["value"],
        seed_est["9x130"]["equal_luminosity_unweighted_used_pb"]["mc_se"],
    )
    epic_275 = (
        seed_est["9x275"]["equal_luminosity_unweighted_used_pb"]["value"],
        seed_est["9x275"]["equal_luminosity_unweighted_used_pb"]["mc_se"],
    )

    # 1. HERA H1 elastic ep -> e mu+ mu- p data benchmark (Phys. Lett. B 583 (2004) 28, Table 5)
    h1_epa = integrate_bdp_epa(
        27.6,
        920.0,
        25.0,
        3600.0,
        abs_t_min=1e-9,
        abs_t_max=10.0,
        m_lep=M_MU,
        hera_h1_cuts=True,
        n_samples=n_epa,
        seed=303,
    )
    h1_4body = integrate_exact_4body(
        27.6,
        920.0,
        25.0,
        900.0,
        q2_max_cut=100.0,
        abs_t_min=1e-7,
        abs_t_max=10.0,
        theta_min=0.02,
        theta_max=math.pi - 0.02,
        m_lep=M_MU,
        mode="hera_h1",
        n_samples=max(n_4body // 2, 20_000),
        seed=304,
    )

    # 2. EpIC low-mass control (9x130, 2 < Q'^2 < 18 GeV^2) and high-mass boxes (8 < M_ee < 14 GeV)
    lm_4body = integrate_exact_4body(9.0, 130.0, 2.0, 18.0, n_samples=n_4body, seed=100)
    lm_epa = integrate_bdp_epa(9.0, 130.0, 2.0, 18.0, n_samples=n_epa, seed=100)

    hm_130_4body = integrate_exact_4body(9.0, 130.0, 64.0, 196.0, n_samples=n_4body, seed=101)
    hm_130_epa = integrate_bdp_epa(9.0, 130.0, 64.0, 196.0, n_samples=n_epa, seed=42)

    hm_275_4body = integrate_exact_4body(9.0, 275.0, 64.0, 196.0, n_samples=n_4body, seed=102)
    hm_275_epa = integrate_bdp_epa(9.0, 275.0, 64.0, 196.0, n_samples=n_epa, seed=102)

    # Selected-count sensitivity accounting for pilot helicity acceptances
    pilot_yield_comparison: dict[str, Any] = {}
    for energy, setting, qed_res in (
        ("9x130", "9x130", hm_130_4body),
        ("9x275", "9x275-hiacc", hm_275_4body),
    ):
        p_hm = REPO / f"analysis/data/bh_pilot/{setting}_hminus.json"
        p_hp = REPO / f"analysis/data/bh_pilot/{setting}_hplus.json"
        if p_hm.is_file() and p_hp.is_file():
            thm = json.loads(p_hm.read_text())
            thp = json.loads(p_hp.read_text())
            acc_hm = float(sum(thm["sumw_bins"])) / float(thm["generated_sumw"])
            acc_hp = float(sum(thp["sumw_bins"])) / float(thp["generated_sumw"])
            sig_hm = float(bench["samples"][energy]["hminus"]["cross_section_pb"])
            sig_hp = float(bench["samples"][energy]["hplus"]["cross_section_pb"])
            eff_xsec_used = 0.5 * (sig_hm * acc_hm + sig_hp * acc_hp)
            eff_xsec_qed = 0.5 * qed_res["bh_labeled_pb"][0] * (acc_hm + acc_hp)
            eff_xsec_iv8 = 0.5 * seed_est[energy]["all_8_seeds_inverse_variance_pb"]["value"] * (acc_hm + acc_hp)
            pilot_yield_comparison[energy] = {
                "pilot_acceptance_hminus": round(acc_hm, 6),
                "pilot_acceptance_hplus": round(acc_hp, 6),
                "accepted_cross_section_used_pb": round(eff_xsec_used, 6),
                "accepted_cross_section_qed_pb": round(eff_xsec_qed, 6),
                "accepted_cross_section_iv8_pb": round(eff_xsec_iv8, 6),
                "qed_relative_to_selected_used_pct": round(100.0 * (eff_xsec_qed / eff_xsec_used - 1.0), 3),
                "iv8_relative_to_selected_used_pct": round(100.0 * (eff_xsec_iv8 / eff_xsec_used - 1.0), 3),
            }

    # 3. Multi-seed Identical-electron Pauli antisymmetrization (cumulative, exclusive Q^2, and detector-level vs W & M)
    n_per_pauli_seed = max(n_4body // 24, 5_000)
    pauli_checks: dict[str, Any] = {}
    for q2_key, q2_cut in (("q2_lt_0p05", 0.05), ("q2_lt_1p0", 1.0), ("q2_lt_10p0", 10.0)):
        pauli_checks[q2_key] = {"q2_max_GeV2": q2_cut}
        for label, ep in (("9x130", 130.0), ("9x275", 275.0)):
            pauli_checks[q2_key][label] = _multiseed_pauli_check(
                ep, q2_min_cut=None, q2_max_cut=q2_cut, n_per_seed=n_per_pauli_seed
            )

    pauli_exclusive_slices: dict[str, Any] = {}
    for s_key, q_lo, q_hi in (
        ("q2_0_to_0p05", None, 0.05),
        ("q2_0p05_to_1p0", 0.05, 1.0),
        ("q2_1p0_to_10p0", 1.0, 10.0),
    ):
        pauli_exclusive_slices[s_key] = {"q2_min_GeV2": 0.0 if q_lo is None else q_lo, "q2_max_GeV2": q_hi}
        for label, ep in (("9x130", 130.0), ("9x275", 275.0)):
            if q_lo is None:
                pauli_exclusive_slices[s_key][label] = pauli_checks["q2_lt_0p05"][label]
            else:
                pauli_exclusive_slices[s_key][label] = _multiseed_pauli_check(
                    ep, q2_min_cut=q_lo, q2_max_cut=q_hi, n_per_seed=n_per_pauli_seed
                )

    n_det_seed = 100_000 if n_4body >= 200_000 else max(n_4body // 12, 4_000)
    detector_pauli_w_mass = {
        "description": (
            "Identical-electron exchange evaluated with the full antisymmetrized amplitude |M_12 - M_21|^2 "
            "and exact swapped-assignment multiplicity (0.5 on D_1 cap D_2, 1.0 on D_1 \\ D_2) through the "
            "actual bh_full_kinematics.cpp electron assignment (central tracker+ECAL |eta|<3.55 vs low-Q^2 "
            "tagger -11.8<eta<-5.85 with -5.85<eta<-3.55 beam-pipe gap, MinUpsilonDiff pair assignment, "
            "Double-Angle/JB W_reco, |(E-pz)-18|<=1.8 GeV, min pT_e > 1.8 GeV, |deta_ee| < 2.8, and "
            "EICrecon-calibrated Roman-Pot/OMD proton tagging)."
        ),
        "9x275_q2_lt_1_5bin": evaluate_detector_pauli_vs_w_and_mass(
            275.0, [20.0, 50.0, 55.0, 60.0, 65.0, 100.0], q2_max_domain=1.0, n_per_seed=n_det_seed, base_seed=810
        ),
        "9x275_q2_lt_10_5bin": evaluate_detector_pauli_vs_w_and_mass(
            275.0, [20.0, 50.0, 55.0, 60.0, 65.0, 100.0], q2_max_domain=10.0, n_per_seed=n_det_seed, base_seed=820
        ),
        "9x275_q2_lt_10_4bin": evaluate_detector_pauli_vs_w_and_mass(
            275.0, [20.0, 45.0, 55.0, 70.0, 100.0], q2_max_domain=10.0, n_per_seed=n_det_seed, base_seed=820
        ),
        "9x130_q2_lt_1_3bin": evaluate_detector_pauli_vs_w_and_mass(
            130.0, [20.0, 40.0, 50.0, 70.0], q2_max_domain=1.0, n_per_seed=n_det_seed, base_seed=840
        ),
        "9x130_q2_lt_10_3bin": evaluate_detector_pauli_vs_w_and_mass(
            130.0, [20.0, 40.0, 50.0, 70.0], q2_max_domain=10.0, n_per_seed=n_det_seed, base_seed=850
        ),
    }

    # 4. Truth-level 4-body QED in the ZEUS exclusive Upsilon window (9.0 <= M <= 10.7 GeV)
    zeus_hera_dimuon_qed = integrate_exact_4body(
        27.5,
        920.0,
        81.0,
        10.7 * 10.7,
        q2_max_cut=1.0,
        abs_t_min=1e-7,
        abs_t_max=5.0,
        theta_min=0.05,
        theta_max=math.pi - 0.05,
        w_min_cut=60.0,
        w_max_cut=130.0,
        m_lep=M_MU,
        mode="zeus_upsilon",
        n_samples=max(n_4body // 2, 20_000),
        seed=401,
    )
    zeus_eic275_ee_qed = integrate_exact_4body(
        9.0,
        275.0,
        81.0,
        10.7 * 10.7,
        q2_max_cut=1.0,
        abs_t_min=1e-7,
        abs_t_max=2.0,
        theta_min=0.05,
        theta_max=math.pi - 0.05,
        w_min_cut=60.0,
        w_max_cut=100.0,
        m_lep=M_E,
        mode="zeus_upsilon",
        n_samples=max(n_4body // 2, 20_000),
        seed=402,
    )

    # 5. Formal HERA statistical hypothesis tests: 1.0x QED vs 0.5x hypothesis
    # H1 Table 5 elastic dsigma/dM (Phys. Lett. B 583 (2004) 28):
    # Elastic rows from Table 5 (stat, syst in pb/GeV):
    #   5.0-6.8:  6.85 +- 0.40 +- 0.95 (total 1.0308)
    #   6.8-8.7:  3.16 +- 0.25 +- 0.44 (total 0.5061)
    #   8.7-10.6: 1.48 +- 0.17 +- 0.21 (total 0.2702)
    #   10.6-12.8:0.78 +- 0.13 +- 0.11 (total 0.1703)
    #   12.8-15.9:0.375+- 0.065+- 0.052(total 0.0832)
    h1_bins_spec = [
        ("5.0_6.8", 6.85, 0.40, 0.95, h1_epa["dsdM_5.0_6.8_pb_per_GeV"]),
        ("6.8_8.7", 3.16, 0.25, 0.44, h1_epa["dsdM_6.8_8.7_pb_per_GeV"]),
        ("8.7_10.6_upsilon_window", 1.48, 0.17, 0.21, h1_epa["dsdM_8.7_10.6_pb_per_GeV"]),
        ("10.6_12.8", 0.78, 0.13, 0.11, h1_epa["dsdM_10.6_12.8_pb_per_GeV"]),
        ("12.8_15.9", 0.375, 0.065, 0.052, h1_epa["dsdM_12.8_15.9_pb_per_GeV"]),
    ]
    h1_table5_dict: dict[str, Any] = {}
    chi2_h1_1p0 = 0.0
    chi2_h1_0p5 = 0.0
    for bkey, dval, dstat, dsyst, qpair in h1_bins_spec:
        dtot = math.hypot(dstat, dsyst)
        tot_se_1 = math.hypot(dtot, qpair[1])
        tot_se_05 = math.hypot(dtot, 0.5 * qpair[1])
        chi2_h1_1p0 += ((dval - qpair[0]) / tot_se_1) ** 2
        chi2_h1_0p5 += ((dval - 0.5 * qpair[0]) / tot_se_05) ** 2
        h1_table5_dict[bkey] = {
            "h1_data": dval,
            "h1_stat_err": dstat,
            "h1_syst_err": dsyst,
            "h1_total_err": round(dtot, 4),
            "independent_qed": _val_err(qpair),
            "pull_1p0x_sigma": round((qpair[0] - dval) / tot_se_1, 3),
            "exclusion_0p5x_sigma": round((dval - 0.5 * qpair[0]) / tot_se_05, 3),
        }

    # H1+ZEUS direct dielectron photoproduction (JHEP 0910 (2009) 013, Table 4):
    # sigma(ep -> e e+e- X, Q^2 < 1 GeV^2) = 0.68 +- 0.04 +- 0.03 pb vs GRAPE 1.0x = 0.69 +- 0.02 pb
    hz_ee_err = math.hypot(0.04, 0.03)
    hz_1p0_pull = (0.68 - 0.69) / math.hypot(hz_ee_err, 0.02)
    hz_0p5_excl = (0.68 - 0.5 * 0.69) / math.hypot(hz_ee_err, 0.5 * 0.02)
    hz_ratio_0p5_excl = (1.079 - 0.5 * 1.04) / 0.141

    # ZEUS exclusive Upsilon photoproduction (Phys. Lett. B 680 (2009) 4, Table 1):
    # Fixed N_tot = S + B = 159 observed events; fitted S_{1S+2S+3S} = 41 +- 13 (30 +- 9 for 1S with 0.73 fraction).
    # Because B = N_tot - S is 100% anti-correlated with S (Cov(S, B) = -Var(S)),
    # predicting B/S = r_0 * alpha implies S_pred(alpha) = N_tot / (1 + r_0 * alpha).
    zeus_n_tot = 159.0
    zeus_s_obs, zeus_s_err = 41.0, 13.0
    r0_epic_zeus_cuts = 2.765
    s_pred_1p0 = zeus_n_tot / (1.0 + r0_epic_zeus_cuts)
    s_pred_0p5 = zeus_n_tot / (1.0 + 0.5 * r0_epic_zeus_cuts)
    zeus_pull_1p0 = (s_pred_1p0 - zeus_s_obs) / zeus_s_err
    zeus_excl_0p5 = (s_pred_0p5 - zeus_s_obs) / zeus_s_err

    delta_chi2_h1 = max(0.0, chi2_h1_0p5 - chi2_h1_1p0)
    delta_chi2_hz = max(0.0, hz_0p5_excl ** 2 - hz_1p0_pull ** 2)
    delta_chi2_zeus = max(0.0, zeus_excl_0p5 ** 2 - zeus_pull_1p0 ** 2)
    joint_delta_chi2 = delta_chi2_h1 + delta_chi2_hz + delta_chi2_zeus

    qed_130_val = hm_130_4body["bh_labeled_pb"][0]
    qed_275_val = hm_275_4body["bh_labeled_pb"][0]

    return {
        "benchmark_file": "analysis/config/bh_generator_benchmark.json",
        "benchmark_sha256": bench_sha256,
        "epic_seed_averaging_prescriptions": seed_est,
        "pilot_selected_yield_sensitivity": pilot_yield_comparison,
        "epic_box_checks": {
            "9x130_low_mass_control_2_to_18_GeV2": {
                "epic_log_pb": {"value": 3342.259816, "mc_se": 116.820105},
                "exact_4body_qed": {k: _val_err(v) for k, v in lm_4body.items()},
                "bdp_epa_pb": _val_err(lm_epa["total_pb"]),
            },
            "9x130_high_mass_64_to_196_GeV2": {
                "epic_benchmark_pb": _val_err(epic_130),
                "epic_all_8_seeds_iv_pb": seed_est["9x130"]["all_8_seeds_inverse_variance_pb"],
                "epic_helicity_grouped_iv_pb": seed_est["9x130"]["helicity_grouped_inverse_variance_pb"],
                "exact_4body_qed": {k: _val_err(v) for k, v in hm_130_4body.items()},
                "bdp_epa_pb": _val_err(hm_130_epa["total_pb"]),
                "qed_relative_to_rate_used_pct": round(100.0 * (qed_130_val / epic_130[0] - 1.0), 3),
                "qed_relative_to_all_8_seeds_iv_pct": round(
                    100.0 * (qed_130_val / seed_est["9x130"]["all_8_seeds_inverse_variance_pb"]["value"] - 1.0), 3
                ),
            },
            "9x275_high_mass_64_to_196_GeV2": {
                "epic_benchmark_pb": _val_err(epic_275),
                "epic_all_8_seeds_iv_pb": seed_est["9x275"]["all_8_seeds_inverse_variance_pb"],
                "epic_helicity_grouped_iv_pb": seed_est["9x275"]["helicity_grouped_inverse_variance_pb"],
                "exact_4body_qed": {k: _val_err(v) for k, v in hm_275_4body.items()},
                "bdp_epa_pb": _val_err(hm_275_epa["total_pb"]),
                "qed_relative_to_rate_used_pct": round(100.0 * (qed_275_val / epic_275[0] - 1.0), 3),
                "qed_relative_to_all_8_seeds_iv_pct": round(
                    100.0 * (qed_275_val / seed_est["9x275"]["all_8_seeds_inverse_variance_pb"]["value"] - 1.0), 3
                ),
            },
        },
        "identical_electron_pauli_checks_fiducial": {
            "fiducial_definition": (
                "8 <= M_ee <= 12 GeV, min(pT_e+, pT_e-) > 1.8 GeV, "
                "|eta_e+ - eta_e-| < 2.8, |eta_e+-| < 3.5, W in [20, 70 or 100] GeV"
            ),
            "regimes": pauli_checks,
            "exclusive_q2_slices": pauli_exclusive_slices,
            "detector_selected_pauli_vs_w_and_mass": detector_pauli_w_mass,
            "usage_note": (
                "Truth-level exclusive_q2_slices ignore scattered-electron tagging and reconstruction assignment; "
                "use detector_selected_pauli_vs_w_and_mass for W- and mass-dependent identical-electron exchange "
                "through the actual bh_full_kinematics.cpp detector acceptance and MinUpsilonDiff pair assignment."
            ),
        },
        "hera_experimental_benchmarks": {
            "h1_elastic_dimuon_plb583_2004_28": {
                "reference": "Phys. Lett. B 583 (2004) 28 [hep-ex/0311015], Sect. 4.2 & Table 5",
                "kinematics": "sqrt(s) = 319 GeV (27.6 x 920 GeV), M > 5 GeV, Pt1 > 2.0 GeV, Pt2 > 1.75 GeV, 20 < theta < 160 deg",
                "calculation_note": (
                    "independent_qed uses Berger-Diehl-Pire leading-twist photoproduction convolved with the "
                    "Budnev equivalent-photon flux (mc_se is Monte Carlo numerical error); exact_4body_qed_5_to_30GeV "
                    "cross-checks the exact four-body Dirac-spinor integral over 5 < M_mumu < 30 GeV."
                ),
                "total_elastic_pb": {
                    "h1_data": {"value": 25.3, "stat": 1.0, "syst": 3.5, "total_err": round(math.hypot(1.0, 3.5), 4)},
                    "grape_v1p1": {"value": 24.6, "uncertainty": 0.3},
                    "independent_qed": _val_err(h1_epa["total_pb"]),
                    "exact_4body_qed_5_to_30GeV": _val_err(h1_4body["bh_labeled_pb"]),
                },
                "table5_dsdM_pb_per_GeV": h1_table5_dict,
            },
            "h1_zeus_combined_multilepton_jhep0910_2009_013": {
                "reference": "JHEP 0910 (2009) 013 [arXiv:0907.3627], Table 4 (0.94 fb^-1, Q^2 < 1 GeV^2)",
                "ee_photoproduction_pb": {"value": 0.68, "stat": 0.04, "syst": 0.03, "total_err": round(hz_ee_err, 4)},
                "mumu_photoproduction_pb": {"value": 0.63, "stat": 0.05, "syst": 0.06, "total_err": round(math.hypot(0.05, 0.06), 4)},
                "grape_ee_prediction_pb": {"value": 0.69, "uncertainty": 0.02},
                "ee_over_mumu_ratio": {"value": 1.079, "uncertainty": 0.141},
                "scope_note": (
                    "Inclusive multi-lepton photoproduction (ep -> e l+l- X, Q^2 < 1 GeV^2) directly tests "
                    "the identical-electron QED normalization (0.68 +- 0.05 pb vs GRAPE 1.0x 0.69 +- 0.02 pb, "
                    "excluding a 0.5x identical-electron factor at 6.57 sigma)."
                ),
            },
            "zeus_exclusive_upsilon_plb680_2009_4": {
                "reference": "Phys. Lett. B 680 (2009) 4 [arXiv:0903.4205], Table 1 (468 pb^-1, 60 < W < 130 GeV)",
                "selection": "9.0 <= M <= 10.7 GeV, Q^2 < 1 GeV^2, pT > 1.5 GeV, |eta_1 - eta_2| <= 1.5, untagged proton",
                "zeus_observed_total": 159,
                "zeus_upsilon_1s2s3s_signal": {"value": 41.0, "uncertainty": 13.0},
                "zeus_upsilon_1s_signal": {"value": 30.0, "uncertainty": 9.0},
                "zeus_bh_background": 118.0,
                "zeus_bh_over_upsilon_1s2s3s": {"value": 2.878, "uncorrelated_gaussian_approx_err": 0.94},
                "zeus_bh_over_upsilon_1s": {"value": 3.933, "uncorrelated_gaussian_approx_err": 1.22},
                "exact_4body_qed_truth_bh_pb": {
                    "hera_27p5x920_dimuon_W60_130": _val_err(zeus_hera_dimuon_qed["bh_labeled_pb"]),
                    "eic_9x275_dielectron_labeled_W60_100": _val_err(zeus_eic275_ee_qed["bh_labeled_pb"]),
                    "eic_9x275_dielectron_pauli_W60_100": _val_err(zeus_eic275_ee_qed["bh_pauli_antisym_pb"]),
                },
                "anticorrelated_signal_test_at_fixed_N159": {
                    "epic_9x275_reco_B_over_S_1p0x": r0_epic_zeus_cuts,
                    "predicted_S_at_1p0x": round(s_pred_1p0, 2),
                    "predicted_S_at_0p5x": round(s_pred_0p5, 2),
                    "pull_1p0x_sigma": round(zeus_pull_1p0, 3),
                    "tension_0p5x_sigma": round(zeus_excl_0p5, 3),
                    "proton_dissociation_note": (
                        "ZEUS Table 1 yields precede the f_p-diss = 25 +- 5% proton-dissociation correction; "
                        "because untagged quasi-elastic BH (ep -> e l+l- Y) and exclusive Upsilon (ep -> e Upsilon Y) "
                        "share comparable ~25% low-mass proton-dissociation admixtures in HERA forward vetoes, "
                        "f_p-diss cancels to first order in B/S, while lAger's Upsilon cross section is anchored "
                        "directly to HERA sigma(gamma p -> Upsilon(1S) p)."
                    ),
                },
            },
        },
        "normalization_1p0x_vs_0p5x_hypothesis_tests": {
            "h1_table5_5bins_chi2_1p0x": round(chi2_h1_1p0, 3),
            "h1_table5_5bins_chi2_0p5x": round(chi2_h1_0p5, 3),
            "h1_table5_exclusion_0p5x_sigma": round(math.sqrt(delta_chi2_h1), 3),
            "h1_total_elastic_exclusion_0p5x_sigma": round(
                (25.3 - 0.5 * h1_epa["total_pb"][0]) / math.hypot(math.hypot(1.0, 3.5), 0.5 * h1_epa["total_pb"][1]),
                3,
            ),
            "h1_zeus_ee_xsec_exclusion_0p5x_sigma": round(hz_0p5_excl, 3),
            "h1_zeus_ee_over_mumu_ratio_exclusion_0p5x_sigma": round(hz_ratio_0p5_excl, 3),
            "zeus_upsilon_window_anticorrelated_tension_0p5x_sigma": round(zeus_excl_0p5, 3),
            "combined_hera_delta_chi2_0p5x_vs_1p0x": round(joint_delta_chi2, 3),
            "combined_hera_exclusion_0p5x_sigma": round(math.sqrt(joint_delta_chi2), 3),
        },
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output", type=Path, default=DEFAULT_OUTPUT, help="Output JSON path")
    ap.add_argument("--samples-4body", type=int, default=240_000, help="4-body QED MC samples per integral")
    ap.add_argument("--samples-epa", type=int, default=1_200_000, help="BDP x EPA MC samples per integral")
    args = ap.parse_args(argv)

    result = run_validation(n_4body=args.samples_4body, n_epa=args.samples_epa)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n")

    hm130 = result["epic_box_checks"]["9x130_high_mass_64_to_196_GeV2"]
    hm275 = result["epic_box_checks"]["9x275_high_mass_64_to_196_GeV2"]
    p005 = result["identical_electron_pauli_checks_fiducial"]["regimes"]["q2_lt_0p05"]
    p100 = result["identical_electron_pauli_checks_fiducial"]["regimes"]["q2_lt_1p0"]
    h1_tot = result["hera_experimental_benchmarks"]["h1_elastic_dimuon_plb583_2004_28"]["total_elastic_pb"]
    hyp = result["normalization_1p0x_vs_0p5x_hypothesis_tests"]
    print(
        f"9x130 (8-14 GeV): EpIC used = {hm130['epic_benchmark_pb']['value']:.2f} +- {hm130['epic_benchmark_pb']['mc_se']:.2f} pb "
        f"(8-seed IV = {hm130['epic_all_8_seeds_iv_pb']['value']:.2f} +- {hm130['epic_all_8_seeds_iv_pb']['mc_se']:.2f} pb) | "
        f"Exact 4-body QED = {hm130['exact_4body_qed']['bh_labeled_pb']['value']:.2f} +- "
        f"{hm130['exact_4body_qed']['bh_labeled_pb']['mc_se']:.2f} pb ({hm130['qed_relative_to_rate_used_pct']:+.2f}% vs used)"
    )
    print(
        f"9x275 (8-14 GeV): EpIC used = {hm275['epic_benchmark_pb']['value']:.2f} +- {hm275['epic_benchmark_pb']['mc_se']:.2f} pb "
        f"(8-seed IV = {hm275['epic_all_8_seeds_iv_pb']['value']:.2f} +- {hm275['epic_all_8_seeds_iv_pb']['mc_se']:.2f} pb) | "
        f"Exact 4-body QED = {hm275['exact_4body_qed']['bh_labeled_pb']['value']:.2f} +- "
        f"{hm275['exact_4body_qed']['bh_labeled_pb']['mc_se']:.2f} pb ({hm275['qed_relative_to_rate_used_pct']:+.2f}% vs used)"
    )
    print(
        f"Pauli / labeled fiducial ratio: Q^2 < 0.05 -> {p005['9x130']['pauli_over_labeled_ratio']:.4f}+-{p005['9x130']['pauli_over_labeled_ratio_mc_se']:.4f} (9x130), "
        f"{p005['9x275']['pauli_over_labeled_ratio']:.4f}+-{p005['9x275']['pauli_over_labeled_ratio_mc_se']:.4f} (9x275) | "
        f"Q^2 < 1 -> {p100['9x130']['pauli_over_labeled_ratio']:.4f}+-{p100['9x130']['pauli_over_labeled_ratio_mc_se']:.4f} (9x130), "
        f"{p100['9x275']['pauli_over_labeled_ratio']:.4f}+-{p100['9x275']['pauli_over_labeled_ratio_mc_se']:.4f} (9x275)"
    )
    print(
        f"H1 elastic M>5 GeV: Data = 25.3 +- 1.0 +- 3.5 pb | GRAPE = 24.6 +- 0.3 pb | "
        f"EPA = {h1_tot['independent_qed']['value']:.2f} +- {h1_tot['independent_qed']['mc_se']:.2f} pb | "
        f"4-body QED = {h1_tot['exact_4body_qed_5_to_30GeV']['value']:.2f} +- {h1_tot['exact_4body_qed_5_to_30GeV']['mc_se']:.2f} pb"
    )
    print(
        f"HERA 0.5x exclusion: H1 Table 5 = {hyp['h1_table5_exclusion_0p5x_sigma']:.2f} sigma, "
        f"H1+ZEUS e+e- = {hyp['h1_zeus_ee_xsec_exclusion_0p5x_sigma']:.2f} sigma, "
        f"ZEUS Upsilon B/S = {hyp['zeus_upsilon_window_anticorrelated_tension_0p5x_sigma']:.2f} sigma -> "
        f"Combined = {hyp['combined_hera_exclusion_0p5x_sigma']:.2f} sigma"
    )
    print(f"Wrote {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
