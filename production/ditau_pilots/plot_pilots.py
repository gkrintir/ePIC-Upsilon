#!/usr/bin/env python3
"""Generate per-sample and cross-sample validation plots for ePIC 26.12.1 Upsilon -> ditau pilots.

Produces:
  1. Individual 4-panel diagnostic cards for all 49 26.12.1 samples under
     work/ditau_pilots/plots/per_sample/<sample_id>.png
  2. Multi-setting (9x130, 9x275-hiacc, 9x275-hidiv + 26.12.1 RNTuple RECO) 6-panel
     per-process validation sheets for all 17 physics processes under
     docs/plots/ditau_pilots/processes/<process_key>.png
  3. Cross-sample physics validation overview figures under docs/plots/ditau_pilots/:
     - overview_cross_sections_and_cutflow.png
     - overview_upsilon_dilepton_feedin.png
     - overview_gg_ditau_continuum.png
     - overview_hadronic_photoprod_dis.png
"""
import argparse
import json
import math
from pathlib import Path
import sys
from typing import Any, Dict, List, Optional, Tuple

import awkward as ak
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import uproot

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from production.ditau_pilots.catalog import (
    BEAM_CONFIGS,
    EXISTING_UPSILON_EE_SAMPLES,
    OSDF_HTTPS_BASE,
    get_pilot_samples,
    upsilon_ee_chunk_url,
)

DEFAULT_WORK_ROOT = REPO_ROOT / "work" / "ditau_pilots"
DEFAULT_SUMMARY_JSON = REPO_ROOT / "analysis" / "data" / "ditau_pilots" / "pilot_validation_summary.json"
DEFAULT_DOCS_PLOT_DIR = REPO_ROOT / "docs" / "plots" / "ditau_pilots"

CHARGE_PDGS = {11, 13, 211, 321, 2212}

SETTING_COLORS = {
    "9x275-hiacc": "#0072B2",
    "9x130": "#D55E00",
    "9x275-hidiv": "#009E73",
}
SETTING_LABELS = {
    "9x275-hiacc": "9x275 GeV (hiacc)",
    "9x130": "9x130 GeV",
    "9x275-hidiv": "9x275 GeV (hidiv)",
}
SETTING_LS = {
    "9x275-hiacc": "-",
    "9x130": "-",
    "9x275-hidiv": "--",
}

PROCESS_GROUPS: List[Tuple[str, str, List[str]]] = [
    ("Upsilon1S_mumu", r"Direct resonant $\Upsilon(1\mathrm{S}) \to \mu^{+}\mu^{-}$ (26.12.1)", ["Upsilon1S_mumu_9x275-hiacc", "Upsilon1S_mumu_9x130", "Upsilon1S_mumu_9x275-hidiv"]),
    ("Upsilon2S_mumu", r"Direct resonant $\Upsilon(2\mathrm{S}) \to \mu^{+}\mu^{-}$ (26.12.1)", ["Upsilon2S_mumu_9x275-hiacc", "Upsilon2S_mumu_9x130", "Upsilon2S_mumu_9x275-hidiv"]),
    ("Upsilon3S_mumu", r"Direct resonant $\Upsilon(3\mathrm{S}) \to \mu^{+}\mu^{-}$ (26.12.1)", ["Upsilon3S_mumu_9x275-hiacc", "Upsilon3S_mumu_9x130", "Upsilon3S_mumu_9x275-hidiv"]),
    ("gg_ditau_continuum", r"Non-resonant continuum $ep \to e'p'\gamma^{*}\gamma^{*} \to e'p'\tau^{+}\tau^{-}$ (CepGen LPAIR)", ["gg_ditau_continuum_9x275-hiacc", "gg_ditau_continuum_9x130", "gg_ditau_continuum_9x275-hidiv"]),
    ("gg_ditau_m6up", r"High-mass continuum $ep \to e'p'\gamma^{*}\gamma^{*} \to e'p'\tau^{+}\tau^{-}$ ($M_{\tau\tau} \geq 6$ GeV)", ["gg_ditau_m6up_9x275-hiacc"]),
    ("rho0_pipi", r"Coherent $\rho^{0}(770) \to \pi^{+}\pi^{-}$ (eSTARlight)", ["rho0_pipi_9x275-hiacc", "rho0_pipi_9x130", "rho0_pipi_9x275-hidiv"]),
    ("omega_incl", r"Coherent $\omega(782) \to \mathrm{inclusive}$ ($\pi^{+}\pi^{-}\pi^{0},\,\pi^{0}\gamma,\,\pi^{+}\pi^{-}$)", ["omega_incl_9x275-hiacc", "omega_incl_9x130", "omega_incl_9x275-hidiv"]),
    ("phi_incl", r"Coherent $\phi(1020) \to \mathrm{inclusive}$ ($K^{+}K^{-},\,K_{L}K_{S},\,\pi^{+}\pi^{-}\pi^{0}$)", ["phi_incl_9x275-hiacc", "phi_incl_9x130", "phi_incl_9x275-hidiv"]),
    ("Jpsi_ee", r"Coherent $J/\psi(1\mathrm{S}) \to e^{+}e^{-}$ (eSTARlight)", ["Jpsi_ee_9x275-hiacc", "Jpsi_ee_9x130", "Jpsi_ee_9x275-hidiv"]),
    ("Jpsi_mumu", r"Coherent $J/\psi(1\mathrm{S}) \to \mu^{+}\mu^{-}$ (eSTARlight)", ["Jpsi_mumu_9x275-hiacc", "Jpsi_mumu_9x130", "Jpsi_mumu_9x275-hidiv"]),
    ("Jpsi_incl", r"Coherent $J/\psi(1\mathrm{S}) \to \mathrm{inclusive}$ (hadrons + $\ell^{+}\ell^{-}$)", ["Jpsi_incl_9x275-hiacc", "Jpsi_incl_9x130", "Jpsi_incl_9x275-hidiv"]),
    ("psi2S_ee", r"Coherent $\psi(2\mathrm{S}) \to e^{+}e^{-}$ (eSTARlight)", ["psi2S_ee_9x275-hiacc", "psi2S_ee_9x130", "psi2S_ee_9x275-hidiv"]),
    ("psi2S_mumu", r"Coherent $\psi(2\mathrm{S}) \to \mu^{+}\mu^{-}$ (eSTARlight)", ["psi2S_mumu_9x275-hiacc", "psi2S_mumu_9x130", "psi2S_mumu_9x275-hidiv"]),
    ("psi2S_incl", r"Coherent $\psi(2\mathrm{S}) \to \mathrm{inclusive}$ ($J/\psi\,\pi^{+}\pi^{-}$, hadrons, $\ell^{+}\ell^{-}$)", ["psi2S_incl_9x275-hiacc", "psi2S_incl_9x130", "psi2S_incl_9x275-hidiv"]),
    ("diffractive_multipion", r"Intact-proton diffractive multi-pion photoproduction $ep \to e'p'X_{\mathrm{multi-}\pi}$", ["diffractive_multipion_9x275-hiacc", "diffractive_multipion_9x130", "diffractive_multipion_9x275-hidiv"]),
    ("photoprod_multipion", r"Inclusive & diffractive multi-pion photoproduction ($Q^{2} \leq 1\,\mathrm{GeV}^{2}$)", ["photoprod_multipion_9x275-hiacc", "photoprod_multipion_9x130", "photoprod_multipion_9x275-hidiv"]),
    ("lowQ2_DIS", r"Low-$Q^{2}$ neutral-current DIS ($1 \leq Q^{2} \leq 10\,\mathrm{GeV}^{2}$)", ["lowQ2_DIS_9x275-hiacc", "lowQ2_DIS_9x130", "lowQ2_DIS_9x275-hidiv"]),
]


def configure_style() -> None:
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans"],
            "mathtext.fontset": "dejavusans",
            "font.size": 10.5,
            "axes.labelsize": 11.0,
            "axes.titlesize": 11.5,
            "axes.linewidth": 1.0,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "axes.axisbelow": True,
            "grid.color": "#E6E8EB",
            "grid.linewidth": 0.75,
            "xtick.direction": "out",
            "ytick.direction": "out",
            "xtick.labelsize": 9.8,
            "ytick.labelsize": 9.8,
            "legend.frameon": True,
            "legend.facecolor": "white",
            "legend.edgecolor": "none",
            "legend.framealpha": 0.88,
            "legend.fontsize": 9.2,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
            "savefig.dpi": 165,
            "pdf.fonttype": 42,
        }
    )


def extract_truth_arrays(tree_path: Path, setting: str) -> Dict[str, Any]:
    """Read event-level truth Q2, W, recoil mass, proton x-angle, prong counts, and visible mass."""
    beam_cfg = BEAM_CONFIGS[setting]
    pbeam = float(beam_cfg["pbeam_GeV"])
    with uproot.open(tree_path) as root_file:
        tree = root_file["hepmc3_tree"]
        n_entries = int(tree.num_entries)
        pid = tree["hepmc3_event/particles/particles.pid"].array()
        st = tree["hepmc3_event/particles/particles.status"].array()
        px = tree["hepmc3_event/particles/particles.momentum.m_v1"].array()
        py = tree["hepmc3_event/particles/particles.momentum.m_v2"].array()
        pz = tree["hepmc3_event/particles/particles.momentum.m_v3"].array()
        en = tree["hepmc3_event/particles/particles.momentum.m_v4"].array()
        links1 = tree["hepmc3_event/links1"].array()
        links2 = tree["hepmc3_event/links2"].array()

    be = (pid == 11) & (st == 4)
    bp = (pid == 2212) & (st == 4)
    k_px = ak.to_numpy(ak.flatten(px[be]))
    k_py = ak.to_numpy(ak.flatten(py[be]))
    k_pz = ak.to_numpy(ak.flatten(pz[be]))
    k_E = ak.to_numpy(ak.flatten(en[be]))
    P_px = ak.to_numpy(ak.flatten(px[bp]))
    P_py = ak.to_numpy(ak.flatten(py[bp]))
    P_pz = ak.to_numpy(ak.flatten(pz[bp]))
    P_E = ak.to_numpy(ak.flatten(en[bp]))
    xangles_mrad = np.arctan2(P_px, P_pz) * 1000.0

    q2_list: List[float] = []
    w_list: List[float] = []
    mrec_list: List[float] = []
    nchg_list: List[int] = []
    eta_chg_list: List[float] = []
    pt_chg_list: List[float] = []
    mvis_2p_list: List[float] = []
    aco_2p_list: List[float] = []

    for i in range(n_entries):
        pids_i = pid[i]
        sts_i = st[i]
        px_i, py_i, pz_i, en_i = px[i], py[i], pz[i], en[i]
        l1_i, l2_i = links1[i], links2[i]

        p_to_vend: Dict[int, int] = {}
        v_to_pout: Dict[int, List[int]] = {}
        for a, b in zip(l1_i, l2_i):
            ai, bi = int(a), int(b)
            if ai > 0 and bi < 0:
                p_to_vend[ai] = bi
            elif ai < 0 and bi > 0:
                v_to_pout.setdefault(ai, []).append(bi)

        be_0idx = next(idx for idx in range(len(pids_i)) if int(pids_i[idx]) == 11 and int(sts_i[idx]) == 4)
        cur_1idx = be_0idx + 1
        se_0idx: Optional[int] = None
        for _step in range(16):
            if int(sts_i[cur_1idx - 1]) == 1:
                se_0idx = cur_1idx - 1
                break
            vend = p_to_vend.get(cur_1idx)
            if vend is None:
                break
            ele_daus = [p1 for p1 in v_to_pout.get(vend, []) if int(pids_i[p1 - 1]) == 11]
            if not ele_daus:
                break
            cur_1idx = max(ele_daus, key=lambda p1: float(en_i[p1 - 1]))
        if se_0idx is None:
            cand_e = [idx for idx in range(len(pids_i)) if int(pids_i[idx]) == 11 and int(sts_i[idx]) == 1]
            if cand_e:
                se_0idx = min(cand_e, key=lambda idx: float(pz_i[idx]))

        rp_cands = [
            idx
            for idx in range(len(pids_i))
            if int(pids_i[idx]) == 2212 and int(sts_i[idx]) == 1 and float(pz_i[idx]) > 0.4 * pbeam
        ]
        rp_0idx: Optional[int] = max(rp_cands, key=lambda idx: float(pz_i[idx])) if rp_cands else None

        if se_0idx is not None:
            kp_E = float(en_i[se_0idx])
            kp_px = float(px_i[se_0idx])
            kp_py = float(py_i[se_0idx])
            kp_pz = float(pz_i[se_0idx])
            q_E = float(k_E[i]) - kp_E
            q_px = float(k_px[i]) - kp_px
            q_py = float(k_py[i]) - kp_py
            q_pz = float(k_pz[i]) - kp_pz
            q2_ev = max(1e-12, -(q_E**2 - q_px**2 - q_py**2 - q_pz**2))
            w2_ev = (
                (q_E + float(P_E[i])) ** 2
                - (q_px + float(P_px[i])) ** 2
                - (q_py + float(P_py[i])) ** 2
                - (q_pz + float(P_pz[i])) ** 2
            )
            q2_list.append(q2_ev)
            w_list.append(math.sqrt(max(0.0, w2_ev)))
            if rp_0idx is not None:
                dE = float(k_E[i]) + float(P_E[i]) - kp_E - float(en_i[rp_0idx])
                dpx = float(k_px[i]) + float(P_px[i]) - kp_px - float(px_i[rp_0idx])
                dpy = float(k_py[i]) + float(P_py[i]) - kp_py - float(py_i[rp_0idx])
                dpz = float(k_pz[i]) + float(P_pz[i]) - kp_pz - float(pz_i[rp_0idx])
                mrec_list.append(math.sqrt(max(0.0, dE**2 - dpx**2 - dpy**2 - dpz**2)))

        prongs = []
        for idx in range(len(pids_i)):
            if idx == se_0idx or idx == rp_0idx or int(sts_i[idx]) != 1:
                continue
            pdg_val = int(pids_i[idx])
            if abs(pdg_val) not in CHARGE_PDGS:
                continue
            px_p, py_p, pz_p, e_p = float(px_i[idx]), float(py_i[idx]), float(pz_i[idx]), float(en_i[idx])
            pt_p = math.hypot(px_p, py_p)
            if pt_p <= 0.15:
                continue
            pmag = math.sqrt(px_p**2 + py_p**2 + pz_p**2)
            eta_p = 0.5 * math.log(max(pmag + pz_p, 1e-12) / max(pmag - pz_p, 1e-12))
            if abs(eta_p) < 3.5:
                eta_chg_list.append(eta_p)
                pt_chg_list.append(pt_p)
                # Sign of charge for PDG IDs in {11, 13, 211, 321, 2212}
                q_sign = -1 if pdg_val in (11, 13, -211, -321, -2212) else 1
                prongs.append((e_p, px_p, py_p, pz_p, q_sign))
        nchg_list.append(len(prongs))
        if len(prongs) == 2 and prongs[0][4] * prongs[1][4] < 0:
            p1, p2 = prongs[0], prongs[1]
            mv = math.sqrt(max(0.0, (p1[0] + p2[0]) ** 2 - (p1[1] + p2[1]) ** 2 - (p1[2] + p2[2]) ** 2 - (p1[3] + p2[3]) ** 2))
            dphi = abs(math.atan2(p1[2], p1[1]) - math.atan2(p2[2], p2[1]))
            if dphi > math.pi:
                dphi = 2.0 * math.pi - dphi
            mvis_2p_list.append(mv)
            aco_2p_list.append(max(1e-6, 1.0 - dphi / math.pi))

    return {
        "entries": n_entries,
        "q2": np.array(q2_list, dtype=float),
        "log10_q2": np.log10(np.maximum(np.array(q2_list, dtype=float), 1e-11)),
        "w": np.array(w_list, dtype=float),
        "mrec": np.array(mrec_list, dtype=float),
        "xangle_mrad": np.asarray(xangles_mrad, dtype=float),
        "nchg": np.array(nchg_list, dtype=int),
        "eta_chg": np.array(eta_chg_list, dtype=float),
        "pt_chg": np.array(pt_chg_list, dtype=float),
        "mvis_2p": np.array(mvis_2p_list, dtype=float),
        "aco_2p": np.array(aco_2p_list, dtype=float),
    }


def extract_reco_arrays(source: str, setting: str, max_events: Optional[int] = None) -> Dict[str, Any]:
    """Read event-level 26.12.1/26.12.0 EICrecon RNTuple distributions (m_vis, A_phi, E/p, M_recoil, cutflow)."""
    beam_cfg = BEAM_CONFIGS[setting]
    pbeam = float(beam_cfg["pbeam_GeV"])
    ebeam = float(beam_cfg["ebeam_GeV"])

    with uproot.open(source) as f:
        tables = f["podio_metadata"]["events___CollectionTypeInfo"].array(entry_stop=1).to_list()
        col_ids = {row["name"]: int(row["collectionID"]) for row in tables[0]}
        central_trk_cid = col_ids.get("CentralCKFTracks", -1)

        ev = f["events"]
        n_total = int(ev.num_entries)
        stop = min(n_total, max_events) if max_events is not None else n_total

        rc_mom = ev["ReconstructedChargedParticles.momentum"].array(entry_stop=stop)
        rc_chg = ev["ReconstructedChargedParticles.charge"].array(entry_stop=stop)
        rc_pdg = ev["ReconstructedChargedParticles.PDG"].array(entry_stop=stop)
        rc_tbeg = ev["ReconstructedChargedParticles.tracks_begin"].array(entry_stop=stop)
        rc_tend = ev["ReconstructedChargedParticles.tracks_end"].array(entry_stop=stop)
        rc_tidx = ev["_ReconstructedChargedParticles_tracks.index"].array(entry_stop=stop)
        rc_tcid = ev["_ReconstructedChargedParticles_tracks.collectionID"].array(entry_stop=stop)

        calo_data = {}
        for cal in ("EcalBarrel", "EcalEndcapN", "EcalEndcapP"):
            calo_data[cal] = (
                col_ids.get(f"{cal}Clusters", -1),
                ev[f"{cal}Clusters.energy"].array(entry_stop=stop),
                ev[f"_{cal}TrackClusterMatches_track.index"].array(entry_stop=stop),
                ev[f"_{cal}TrackClusterMatches_track.collectionID"].array(entry_stop=stop),
                ev[f"_{cal}TrackClusterMatches_cluster.index"].array(entry_stop=stop),
                ev[f"_{cal}TrackClusterMatches_cluster.collectionID"].array(entry_stop=stop),
            )

        rp_mom = ev["ForwardRomanPotRecParticles.momentum"].array(entry_stop=stop)
        rp_en = ev["ForwardRomanPotRecParticles.energy"].array(entry_stop=stop)
        om_mom = ev["ForwardOffMRecParticles.momentum"].array(entry_stop=stop)
        om_en = ev["ForwardOffMRecParticles.energy"].array(entry_stop=stop)
        tag_mom = ev["TaggerTrackerReconstructedParticles.momentum"].array(entry_stop=stop)

    P_beam = np.array([math.hypot(pbeam, 0.938272), -pbeam * math.sin(0.025), 0.0, pbeam * math.cos(0.025)])
    k_beam = np.array([math.hypot(ebeam, 0.000511), 0.0, 0.0, -ebeam])

    mvis_all: List[float] = []
    aco_all: List[float] = []
    ep_ratios: List[float] = []
    recoil_dt: List[float] = []
    n_central_tracks: List[int] = []
    counts = {
        "events": stop,
        "ptag": 0,
        "etag": 0,
        "two_prong_os": 0,
        "four_prong": 0,
        "ditau_kin": 0,
        "ditau_kin_ptag": 0,
        "ditau_kin_dt_recoil": 0,
        "kin_ee": 0,
        "kin_eh": 0,
        "kin_mumu": 0,
        "kin_muh": 0,
        "kin_hh": 0,
    }

    for i in range(stop):
        trk_ecal: Dict[int, float] = {}
        for _cal, (ccid, cen, mt_idx, mt_cid, mc_idx, mc_cid) in calo_data.items():
            for k_rel in range(len(mt_idx[i])):
                if int(mt_cid[i][k_rel]) == central_trk_cid and int(mc_cid[i][k_rel]) == ccid:
                    t_i = int(mt_idx[i][k_rel])
                    c_i = int(mc_idx[i][k_rel])
                    if 0 <= c_i < len(cen[i]):
                        trk_ecal[t_i] = trk_ecal.get(t_i, 0.0) + float(cen[i][c_i])

        p_prime = None
        for fmom, fen in ((rp_mom[i], rp_en[i]), (om_mom[i], om_en[i])):
            if p_prime is not None:
                break
            for j in range(len(fen)):
                if float(fen[j]) > 0.5 * pbeam:
                    px_p, py_p, pz_p = float(fmom.x[j]), float(fmom.y[j]), float(fmom.z[j])
                    p_prime = np.array([math.sqrt(px_p**2 + py_p**2 + pz_p**2 + 0.938272**2), px_p, py_p, pz_p])
                    break
        if p_prime is not None:
            counts["ptag"] += 1

        k_prime = None
        best_tag_p = -1.0
        for j in range(len(tag_mom.x[i])):
            tx, ty, tz = float(tag_mom.x[i][j]), float(tag_mom.y[i][j]), float(tag_mom.z[i][j])
            tp = math.sqrt(tx**2 + ty**2 + tz**2)
            if tz < 0.0 and tp > best_tag_p:
                best_tag_p = tp
                k_prime = np.array([math.hypot(tp, 0.000511), tx, ty, tz])

        central_tracks = []
        for r in range(len(rc_chg[i])):
            b_idx, e_idx = int(rc_tbeg[i][r]), int(rc_tend[i][r])
            c_trk_index = -1
            for rel_j in range(b_idx, e_idx):
                if int(rc_tcid[i][rel_j]) == central_trk_cid:
                    c_trk_index = int(rc_tidx[i][rel_j])
                    break
            if c_trk_index < 0:
                continue
            px_t, py_t, pz_t = float(rc_mom.x[i][r]), float(rc_mom.y[i][r]), float(rc_mom.z[i][r])
            pt_t = math.hypot(px_t, py_t)
            p_t = math.sqrt(px_t**2 + py_t**2 + pz_t**2)
            if pt_t < 0.2 or p_t <= 0.0:
                continue
            q_t = float(rc_chg[i][r])
            if abs(q_t) < 0.5:
                continue
            ecal_e = trk_ecal.get(c_trk_index, 0.0)
            ep_ratio = ecal_e / p_t
            ep_ratios.append(ep_ratio)
            pdg_t = abs(int(rc_pdg[i][r]))
            is_ele = 0.70 <= ep_ratio <= 1.30
            is_mu = (not is_ele) and (pdg_t == 13 or (0.0 < ecal_e < 0.45 and p_t > 1.2))
            kind = "e" if is_ele else ("mu" if is_mu else "h")
            central_tracks.append(
                {
                    "px": px_t,
                    "py": py_t,
                    "pz": pz_t,
                    "p": p_t,
                    "q": 1 if q_t > 0 else -1,
                    "ep": ep_ratio,
                    "kind": kind,
                }
            )

        if k_prime is None and len(central_tracks) == 3:
            back_eles = [idx_t for idx_t, t in enumerate(central_tracks) if t["q"] < 0 and t["kind"] == "e" and t["pz"] < -1.0]
            if back_eles:
                best_be = min(back_eles, key=lambda idx_t: central_tracks[idx_t]["pz"])
                bt = central_tracks.pop(best_be)
                k_prime = np.array([math.hypot(bt["p"], 0.000511), bt["px"], bt["py"], bt["pz"]])

        if k_prime is not None:
            counts["etag"] += 1
        n_central_tracks.append(len(central_tracks))

        recoil_mass = None
        if p_prime is not None and k_prime is not None:
            miss = k_beam + P_beam - k_prime - p_prime
            m2 = miss[0] ** 2 - miss[1] ** 2 - miss[2] ** 2 - miss[3] ** 2
            recoil_mass = math.sqrt(max(0.0, m2))
            recoil_dt.append(recoil_mass)

        if len(central_tracks) == 4 and sum(t["q"] for t in central_tracks) == 0:
            counts["four_prong"] += 1

        if len(central_tracks) == 2 and central_tracks[0]["q"] * central_tracks[1]["q"] < 0:
            counts["two_prong_os"] += 1
            t1, t2 = central_tracks[0], central_tracks[1]
            m1 = 0.000511 if t1["kind"] == "e" else (0.105658 if t1["kind"] == "mu" else 0.13957)
            m2 = 0.000511 if t2["kind"] == "e" else (0.105658 if t2["kind"] == "mu" else 0.13957)
            s_e = math.hypot(t1["p"], m1) + math.hypot(t2["p"], m2)
            s_px, s_py, s_pz = t1["px"] + t2["px"], t1["py"] + t2["py"], t1["pz"] + t2["pz"]
            mvis = math.sqrt(max(0.0, s_e**2 - s_px**2 - s_py**2 - s_pz**2))
            dphi = abs(math.atan2(t1["py"], t1["px"]) - math.atan2(t2["py"], t2["px"]))
            if dphi > math.pi:
                dphi = 2.0 * math.pi - dphi
            aco = max(1e-6, 1.0 - dphi / math.pi)
            mvis_all.append(mvis)
            aco_all.append(aco)

            pair_kinds = tuple(sorted((t1["kind"], t2["kind"])))
            if (1.5 <= mvis <= 8.5) and (aco > 0.01):
                counts["ditau_kin"] += 1
                if pair_kinds == ("e", "e"):
                    counts["kin_ee"] += 1
                elif pair_kinds == ("e", "h"):
                    counts["kin_eh"] += 1
                elif pair_kinds == ("mu", "mu"):
                    counts["kin_mumu"] += 1
                elif pair_kinds == ("h", "mu"):
                    counts["kin_muh"] += 1
                elif pair_kinds == ("h", "h"):
                    counts["kin_hh"] += 1
                if p_prime is not None:
                    counts["ditau_kin_ptag"] += 1
                if recoil_mass is not None and 8.5 <= recoil_mass <= 11.0:
                    counts["ditau_kin_dt_recoil"] += 1

    return {
        "counts": counts,
        "mvis": np.array(mvis_all, dtype=float),
        "aco": np.array(aco_all, dtype=float),
        "ep": np.array(ep_ratios, dtype=float),
        "recoil_dt": np.array(recoil_dt, dtype=float),
        "ntracks": np.array(n_central_tracks, dtype=int),
    }


def _mrec_axis_range(arrays_list: List[np.ndarray]) -> Tuple[float, float]:
    valid = [a for a in arrays_list if len(a) > 0]
    if not valid:
        return (0.0, 14.0)
    all_v = np.concatenate(valid)
    p95 = float(np.percentile(all_v, 95))
    hi = max(12.5, min(25.0, p95 * 1.18))
    return (0.0, hi)


def _mvis_axis_range(arrays_list: List[np.ndarray]) -> Tuple[float, float]:
    valid = [a for a in arrays_list if len(a) > 0]
    if not valid:
        return (0.0, 11.5)
    all_v = np.concatenate(valid)
    mx = float(np.max(all_v))
    if mx <= 4.5:
        return (0.0, 9.5)
    return (0.0, max(11.2, min(14.0, mx * 1.1)))


def plot_single_sample_card(
    sample: Dict[str, Any],
    meta: Dict[str, Any],
    truth: Dict[str, Any],
    reco: Optional[Dict[str, Any]],
    out_path: Path,
) -> None:
    """Write an individual 4-panel per-sample diagnostic figure."""
    sid = sample["id"]
    setting = sample["setting"]
    color = SETTING_COLORS[setting]

    fig, axes = plt.subplots(2, 2, figsize=(10.6, 7.8))
    fig.subplots_adjust(top=0.82, bottom=0.09, left=0.08, right=0.97, hspace=0.35, wspace=0.25)

    fig.text(0.08, 0.948, f"ePIC 26.12.1 Pilot Validation  ·  {sid}", fontsize=14.5, weight="bold", color="#111827")
    fig.text(
        0.08,
        0.908,
        f"{sample['process']}   |   {SETTING_LABELS[setting]}   |   "
        f"sigma = {meta['cross_section_pb']:.4g} pb   |   abconv: {meta['abconv_preset']}",
        fontsize=10.1,
        color="#374151",
    )
    fig.text(
        0.08,
        0.872,
        f"Truth N = {truth['entries']}  (proton x-angle = {float(np.mean(truth['xangle_mrad'])):.2f} mrad)"
        + (f"   ·   26.12.1 EICrecon RNTuple N = {reco['counts']['events']}" if reco is not None else "   ·   EVGEN + abconv verified"),
        fontsize=9.6,
        weight="bold",
        color="#8B3A0E",
    )

    # (a) log10(Q2)
    ax = axes[0, 0]
    bins_q2 = np.linspace(-10.0, 1.3, 30)
    ax.hist(truth["log10_q2"], bins=bins_q2, color=color, alpha=0.25, edgecolor=color, lw=1.4, label="Truth scattered e'")
    q2_lim = float(sample["q2_max_GeV2"])
    ax.axvline(math.log10(q2_lim), color="#B91C1C", ls="--", lw=1.3, label=f"$Q^2_{{\\max}} = {q2_lim:g}\\,\\mathrm{{GeV}}^2$")
    if float(sample["q2_min_GeV2"]) > 0:
        q2_lo = float(sample["q2_min_GeV2"])
        ax.axvline(math.log10(q2_lo), color="#6B7280", ls=":", lw=1.3, label=f"$Q^2_{{\\min}} = {q2_lo:g}\\,\\mathrm{{GeV}}^2$")
    ax.set_xlabel(r"$\log_{10}(Q^{2}\;[\mathrm{GeV}^{2}])$")
    ax.set_ylabel("Pilot events")
    ax.set_title("(a) Virtuality $Q^{2}$", loc="left", weight="bold")
    ax.legend(loc="upper left")

    # (b) W_gp
    ax = axes[0, 1]
    w_hi = 72.0 if setting == "9x130" else 104.0
    ax.hist(truth["w"], bins=np.linspace(0.0, w_hi, 28), color=color, alpha=0.25, edgecolor=color, lw=1.4)
    ax.axvline(BEAM_CONFIGS[setting]["w_max_GeV"], color="#6B7280", ls=":", lw=1.2, label=f"$\\sqrt{{s}} = {BEAM_CONFIGS[setting]['w_max_GeV']:.1f}$ GeV")
    ax.set_xlabel(r"$W_{\gamma p}$ [GeV]")
    ax.set_ylabel("Pilot events")
    ax.set_title(r"(b) $\gamma^{*}p$ center-of-mass energy $W_{\gamma p}$", loc="left", weight="bold")
    ax.legend(loc="upper right")

    # (c) Truth recoil mass M_recoil
    ax = axes[1, 0]
    lo_r, hi_r = _mrec_axis_range([truth["mrec"]])
    ax.axvspan(8.5, 11.0, color="#FDE68A", alpha=0.45, label=r"$\Upsilon$ recoil window [8.5, 11] GeV")
    if len(truth["mrec"]) > 0:
        in_win = 100.0 * float(np.mean((truth["mrec"] >= 8.5) & (truth["mrec"] <= 11.0)))
        ax.hist(
            np.clip(truth["mrec"], lo_r, hi_r),
            bins=np.linspace(lo_r, hi_r, 32),
            color=color,
            alpha=0.28,
            edgecolor=color,
            lw=1.4,
            label=f"Truth $M_{{\\mathrm{{recoil}}}}$ ({in_win:.1f}% in window)",
        )
    ax.set_xlabel(r"Truth recoil mass $\sqrt{(k + P - k' - P')^{2}}$ [GeV]")
    ax.set_ylabel("Intact-proton events")
    ax.set_title("(c) Double-tagged recoil mass", loc="left", weight="bold")
    ax.legend(loc="upper right")

    # (d) Visible 2-prong mass (Truth + 26.12.1 RECO if present) or prong multiplicity
    ax = axes[1, 1]
    ax.axvspan(1.5, 8.5, color="#DBEAFE", alpha=0.48, label="Ditau $m_{\\mathrm{vis}} \\in [1.5, 8.5]$ GeV")
    lo_v, hi_v = _mvis_axis_range([truth["mvis_2p"]] + ([reco["mvis"]] if reco is not None else []))
    bins_v = np.linspace(lo_v, hi_v, 28)
    if len(truth["mvis_2p"]) > 0:
        ax.hist(
            np.clip(truth["mvis_2p"], lo_v, hi_v),
            bins=bins_v,
            density=True,
            histtype="step",
            color=color,
            lw=1.7,
            label=f"Truth OS 2-prong (N={len(truth['mvis_2p'])})",
        )
    if reco is not None and len(reco["mvis"]) > 0:
        ax.hist(
            np.clip(reco["mvis"], lo_v, hi_v),
            bins=bins_v,
            density=True,
            color="#111827",
            alpha=0.28,
            edgecolor="#111827",
            lw=1.4,
            label=f"26.12.1 RECO OS 2-prong (N={len(reco['mvis'])})",
        )
    ax.set_xlabel(r"2-prong visible invariant mass $m_{\mathrm{vis}}$ [GeV]")
    ax.set_ylabel("Normalized shape")
    ax.set_title("(d) Two-prong visible mass $m_{\\mathrm{vis}}$", loc="left", weight="bold")
    ax.legend(loc="upper right")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)


def plot_process_group_sheet(
    proc_key: str,
    proc_title: str,
    sample_ids: List[str],
    catalog_by_id: Dict[str, Dict[str, Any]],
    meta_by_id: Dict[str, Dict[str, Any]],
    truth_by_id: Dict[str, Dict[str, Any]],
    reco_by_id: Dict[str, Dict[str, Any]],
    ref_signal_reco: Dict[str, Any],
    out_path: Path,
) -> None:
    """Write a 6-panel multi-setting + 26.12.1 RNTuple RECO validation sheet for one physics process."""
    fig, axes = plt.subplots(2, 3, figsize=(14.6, 8.8))
    fig.subplots_adjust(top=0.82, bottom=0.09, left=0.055, right=0.985, hspace=0.36, wspace=0.25)

    xsec_parts = []
    for sid in sample_ids:
        st_name = catalog_by_id[sid]["setting"]
        xs = meta_by_id[sid]["cross_section_pb"]
        if st_name in ("9x275-hiacc", "9x130") or len(sample_ids) == 1:
            xsec_parts.append(f"{SETTING_LABELS[st_name]}: sigma = {xs:.4g} pb")
    reco_sids = [sid for sid in sample_ids if sid in reco_by_id]
    reco_settings = [catalog_by_id[sid]["setting"] for sid in reco_sids]

    fig.text(0.055, 0.950, proc_title, fontsize=15.0, weight="bold", color="#111827")
    fig.text(0.055, 0.911, "   ·   ".join(xsec_parts), fontsize=10.4, color="#374151")
    fig.text(
        0.055,
        0.875,
        f"ePIC 26.12.1 orderA + abconv ({len(sample_ids)} beam/optics settings x 500 events)"
        + (
            f"   ·   Full Geant4 npsim + EICrecon RNTuple ({', '.join(reco_settings)})"
            if reco_settings
            else "   ·   Companion full Sim/Reco validated in inclusive/mumu sibling channel"
        ),
        fontsize=9.7,
        weight="bold",
        color="#8B3A0E",
    )

    # (a) log10(Q^2)
    ax = axes[0, 0]
    bins_q2 = np.linspace(-10.0, 1.25, 28)
    for sid in sample_ids:
        st_name = catalog_by_id[sid]["setting"]
        tr = truth_by_id[sid]
        ax.hist(
            tr["log10_q2"],
            bins=bins_q2,
            histtype="step",
            lw=1.8,
            ls=SETTING_LS[st_name],
            color=SETTING_COLORS[st_name],
            label=SETTING_LABELS[st_name],
        )
    q2_max_ref = float(catalog_by_id[sample_ids[0]]["q2_max_GeV2"])
    ax.axvline(math.log10(q2_max_ref), color="#B91C1C", ls=":", lw=1.3, label=f"$Q^2_{{\\max}}={q2_max_ref:g}\\,\\mathrm{{GeV}}^2$")
    ax.set_xlabel(r"$\log_{10}(Q^{2}\;[\mathrm{GeV}^{2}])$")
    ax.set_ylabel("Events / bin (500 gen)")
    ax.set_title("(a) Scattered-electron virtuality $Q^{2}$", loc="left", weight="bold")
    ax.legend(loc="upper left", fontsize=8.5)

    # (b) W_gp
    ax = axes[0, 1]
    bins_w = np.linspace(0.0, 102.0, 28)
    for sid in sample_ids:
        st_name = catalog_by_id[sid]["setting"]
        tr = truth_by_id[sid]
        ax.hist(
            tr["w"],
            bins=bins_w,
            histtype="step",
            lw=1.8,
            ls=SETTING_LS[st_name],
            color=SETTING_COLORS[st_name],
            label=f"{st_name} (med {float(np.median(tr['w'])):.1f} GeV)",
        )
    ax.axvline(68.43, color=SETTING_COLORS["9x130"], ls=":", lw=1.1)
    ax.axvline(99.50, color=SETTING_COLORS["9x275-hiacc"], ls=":", lw=1.1)
    ax.set_xlabel(r"$W_{\gamma p}$ [GeV]")
    ax.set_ylabel("Events / bin")
    ax.set_title(r"(b) $\gamma^{*}p$ center-of-mass energy $W_{\gamma p}$", loc="left", weight="bold")
    ax.legend(loc="upper right", fontsize=8.5)

    # (c) Truth double-tagged recoil mass M_recoil
    ax = axes[0, 2]
    lo_r, hi_r = _mrec_axis_range([truth_by_id[sid]["mrec"] for sid in sample_ids])
    bins_r = np.linspace(lo_r, hi_r, 30)
    ax.axvspan(8.5, 11.0, color="#FDE68A", alpha=0.45, label=r"$\Upsilon$ recoil [8.5, 11] GeV")
    for sid in sample_ids:
        st_name = catalog_by_id[sid]["setting"]
        mr = truth_by_id[sid]["mrec"]
        if len(mr) > 0:
            frac = 100.0 * float(np.mean((mr >= 8.5) & (mr <= 11.0)))
            ax.hist(
                np.clip(mr, lo_r, hi_r),
                bins=bins_r,
                histtype="step",
                lw=1.8,
                ls=SETTING_LS[st_name],
                color=SETTING_COLORS[st_name],
                label=f"{st_name}: {frac:.1f}% in $\\Upsilon$ win",
            )
    ax.set_xlabel(r"Truth recoil mass $\sqrt{(k+P-k'-P')^{2}}$ [GeV]")
    ax.set_ylabel("Intact-proton events")
    ax.set_title("(c) Double-tagged recoil mass", loc="left", weight="bold")
    ax.legend(loc="upper right", fontsize=8.3)

    # (d) Central charged-prong multiplicity N_chg (|eta|<3.5, pT>0.15 GeV)
    ax = axes[1, 0]
    max_n = max(8, max(int(np.max(truth_by_id[sid]["nchg"])) for sid in sample_ids))
    max_n = min(14, max_n)
    bins_n = np.arange(-0.5, max_n + 1.5, 1.0)
    for sid in sample_ids:
        st_name = catalog_by_id[sid]["setting"]
        nc = np.clip(truth_by_id[sid]["nchg"], 0, max_n)
        f2 = 100.0 * float(np.mean(truth_by_id[sid]["nchg"] == 2))
        f4 = 100.0 * float(np.mean(truth_by_id[sid]["nchg"] == 4))
        ax.hist(
            nc,
            bins=bins_n,
            density=True,
            histtype="step",
            lw=1.8,
            ls=SETTING_LS[st_name],
            color=SETTING_COLORS[st_name],
            label=f"{st_name} (2p:{f2:.0f}%, 4p:{f4:.0f}%)",
        )
    ax.axvline(2.0, color="#1D4ED8", ls=":", lw=1.1)
    ax.axvline(4.0, color="#7C3AED", ls=":", lw=1.1)
    ax.set_xticks(range(0, max_n + 1, 1 if max_n <= 10 else 2))
    ax.set_xlabel(r"Central charged prongs $N_{\mathrm{chg}}$ ($|\eta|<3.5,\,p_{T}>0.15$ GeV)")
    ax.set_ylabel("Event fraction")
    ax.set_title("(d) Central prong multiplicity (1x1 vs 1x3)", loc="left", weight="bold")
    ax.legend(loc="upper right", fontsize=8.3)

    # (e) Visible OS 2-prong mass: Truth + 26.12.1 RECO vs Upsilon(1S)->tautau signal shape
    ax = axes[1, 1]
    ax.axvspan(1.5, 8.5, color="#DBEAFE", alpha=0.45, label="Ditau $m_{\\mathrm{vis}} \\in [1.5, 8.5]$ GeV")
    all_mvis_arrays = [truth_by_id[sid]["mvis_2p"] for sid in sample_ids] + [reco_by_id[sid]["mvis"] for sid in reco_sids]
    lo_v, hi_v = _mvis_axis_range(all_mvis_arrays)
    bins_v = np.linspace(lo_v, hi_v, 24)
    if len(ref_signal_reco["mvis"]) > 0:
        ax.hist(
            np.clip(ref_signal_reco["mvis"], lo_v, hi_v),
            bins=bins_v,
            density=True,
            color="#9CA3AF",
            alpha=0.25,
            edgecolor="#6B7280",
            ls="--",
            lw=1.1,
            label=r"Ref $\Upsilon(1\mathrm{S})\to\tau\tau$ RECO",
        )
    primary_sid = sample_ids[0]
    if len(truth_by_id[primary_sid]["mvis_2p"]) > 0:
        ax.hist(
            np.clip(truth_by_id[primary_sid]["mvis_2p"], lo_v, hi_v),
            bins=bins_v,
            density=True,
            histtype="step",
            color=SETTING_COLORS[catalog_by_id[primary_sid]["setting"]],
            lw=1.8,
            label=f"Truth 2-prong ({catalog_by_id[primary_sid]['setting']})",
        )
    for rsid in reco_sids:
        rmv = reco_by_id[rsid]["mvis"]
        if len(rmv) > 0:
            rst = catalog_by_id[rsid]["setting"]
            ax.hist(
                np.clip(rmv, lo_v, hi_v),
                bins=bins_v,
                density=True,
                histtype="stepfilled" if rsid == reco_sids[0] else "step",
                alpha=0.30 if rsid == reco_sids[0] else 1.0,
                color="#111827" if rsid == reco_sids[0] else SETTING_COLORS[rst],
                edgecolor="#111827" if rsid == reco_sids[0] else SETTING_COLORS[rst],
                lw=1.6,
                label=f"26.12.1 RECO {rst} (N={len(rmv)})",
            )
    ax.set_xlabel(r"Opposite-sign 2-prong $m_{\mathrm{vis}}$ [GeV]")
    ax.set_ylabel("Normalized density")
    ax.set_title(r"(e) Visible mass $m_{\mathrm{vis}}$ vs $\Upsilon(1\mathrm{S})\to\tau\tau$", loc="left", weight="bold")
    ax.legend(loc="upper right", fontsize=8.1)

    # (f) 26.12.1 EICrecon RNTuple selection survival (or central charged eta if EVGEN-only)
    ax = axes[1, 2]
    if reco_sids:
        stages = ["All\nRECO", "Proton\ntag", "Low-$Q^2$\n$e'$ tag", "2-prong\nOS", "4-prong\n($Q=0$)", "Ditau\nkin", "Ditau\n+$p'$ tag", "DT $\\Upsilon$\nrecoil"]
        stage_keys = ["events", "ptag", "etag", "two_prong_os", "four_prong", "ditau_kin", "ditau_kin_ptag", "ditau_kin_dt_recoil"]
        x = np.arange(len(stages))
        width = 0.75 / max(1, len(reco_sids))
        for idx_r, rsid in enumerate(reco_sids):
            rst = catalog_by_id[rsid]["setting"]
            cts = reco_by_id[rsid]["counts"]
            denom = max(1, cts["events"])
            vals = [100.0 * cts[k] / denom for k in stage_keys]
            offset = (idx_r - 0.5 * (len(reco_sids) - 1)) * width
            bars = ax.bar(x + offset, vals, width=width * 0.92, color=SETTING_COLORS[rst], alpha=0.85, label=f"RECO {rst} (N={denom})")
            if len(reco_sids) == 1:
                for bx, v_pct, raw_k in zip(bars, vals, stage_keys):
                    ax.text(
                        bx.get_x() + bx.get_width() / 2.0,
                        v_pct + 2.0,
                        f"{cts[raw_k]}",
                        ha="center",
                        va="bottom",
                        fontsize=8.2,
                        color="#111827",
                    )
        ax.set_xticks(x)
        ax.set_xticklabels(stages, fontsize=8.3)
        ax.set_ylim(0, 114)
        ax.set_ylabel("Selection efficiency [%]")
        ax.set_title("(f) 26.12.1 EICrecon RNTuple cutflow", loc="left", weight="bold")
        ax.legend(loc="upper right", fontsize=8.3)
    else:
        bins_eta = np.linspace(-3.5, 3.5, 29)
        for sid in sample_ids:
            st_name = catalog_by_id[sid]["setting"]
            ax.hist(
                truth_by_id[sid]["eta_chg"],
                bins=bins_eta,
                histtype="step",
                lw=1.8,
                ls=SETTING_LS[st_name],
                color=SETTING_COLORS[st_name],
                label=SETTING_LABELS[st_name],
            )
        ax.set_xlabel(r"Central charged pseudorapidity $\eta$")
        ax.set_ylabel("Charged particles / bin")
        ax.set_title(r"(f) Central final-state $\eta$ acceptance", loc="left", weight="bold")
        ax.legend(loc="upper right", fontsize=8.5)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)


def plot_overview_cross_sections_and_cutflow(
    summary: Dict[str, Any],
    out_path: Path,
) -> None:
    """Overview 1: Cross sections across 9 orders of magnitude & 9x275-hiacc 2.5 fb^-1 cutflow comparison."""
    pilots_hiacc = [
        r for r in summary["pilots_26_12_1"] if r["simreco_completed"] and r["setting"] == "9x275-hiacc"
    ]
    ref_sig = summary["reference_signal_26_12_1_ditau"]
    ee_1s = summary["existing_26_12_0_upsilon_ee_feedin"]["Upsilon1S_ee_9x275-hiacc"]

    rows = [
        (r"$\Upsilon(1\mathrm{S})\to\tau^{+}\tau^{-}$ (26.12.1 signal)", ref_sig["visible_sigma_pb"], ref_sig["expected_yields_at_2p5fb"]["total_produced"], ref_sig["expected_yields_at_2p5fb"]["ditau_kin_all_2prong"], ref_sig["expected_yields_at_2p5fb"]["ditau_kin_and_ptag"], ref_sig["expected_yields_at_2p5fb"]["ditau_kin_double_tag_upsilon_recoil"], "#111827"),
        (r"$\Upsilon(1\mathrm{S})\to e^{+}e^{-}$ (26.12.0 OSDF)", ee_1s["visible_sigma_pb"], ee_1s["expected_yields_at_lumi"]["total_produced"], ee_1s["expected_yields_at_lumi"]["ditau_kin_ee_feedin"] + ee_1s["expected_yields_at_lumi"]["ditau_kin_eh_feedin"], ee_1s["expected_yields_at_lumi"]["ditau_kin_ptag_feedin"], 0.0, "#2563EB"),
    ]
    label_map = {
        "Upsilon1S_mumu_9x275-hiacc": (r"$\Upsilon(1\mathrm{S})\to\mu^{+}\mu^{-}$", "#3B82F6"),
        "Upsilon2S_mumu_9x275-hiacc": (r"$\Upsilon(2\mathrm{S})\to\mu^{+}\mu^{-}$", "#60A5FA"),
        "Upsilon3S_mumu_9x275-hiacc": (r"$\Upsilon(3\mathrm{S})\to\mu^{+}\mu^{-}$", "#93C5FD"),
        "gg_ditau_continuum_9x275-hiacc": (r"$\gamma^{*}\gamma^{*}\to\tau^{+}\tau^{-}$ ($M \geq 2m_{\tau}$)", "#D55E00"),
        "gg_ditau_m6up_9x275-hiacc": (r"$\gamma^{*}\gamma^{*}\to\tau^{+}\tau^{-}$ ($M \geq 6$ GeV)", "#F97316"),
        "Jpsi_mumu_9x275-hiacc": (r"Coherent $J/\psi\to\mu^{+}\mu^{-}$", "#009E73"),
        "psi2S_incl_9x275-hiacc": (r"Coherent $\psi(2\mathrm{S})\to\mathrm{incl}$", "#10B981"),
        "Jpsi_incl_9x275-hiacc": (r"Coherent $J/\psi\to\mathrm{incl}$", "#34D399"),
        "phi_incl_9x275-hiacc": (r"Coherent $\phi(1020)\to\mathrm{incl}$", "#059669"),
        "lowQ2_DIS_9x275-hiacc": (r"Low-$Q^{2}$ NC DIS ($1\text{–}10\,\mathrm{GeV}^{2}$)", "#7C3AED"),
        "omega_incl_9x275-hiacc": (r"Coherent $\omega(782)\to\mathrm{incl}$", "#047857"),
        "diffractive_multipion_9x275-hiacc": (r"Intact-$p$ diffractive multi-$\pi$", "#A855F7"),
        "rho0_pipi_9x275-hiacc": (r"Coherent $\rho^{0}(770)\to\pi^{+}\pi^{-}$", "#065F46"),
        "photoprod_multipion_9x275-hiacc": (r"Inclusive/diffractive multi-$\pi$", "#9333EA"),
    }
    by_id = {r["id"]: r for r in pilots_hiacc}
    for sid, (lbl, col) in label_map.items():
        r = by_id[sid]
        y = r["reco_26_12_1_audit"]["expected_yields_at_lumi"]
        rows.append((lbl, r["cross_section_pb"], y["total_produced"], y["ditau_kin_all_2prong"], y["ditau_kin_and_ptag"], y["ditau_kin_double_tag_upsilon_recoil"], col))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 7.8), sharey=True)
    fig.subplots_adjust(top=0.82, bottom=0.10, left=0.24, right=0.97, wspace=0.12)

    fig.text(0.04, 0.945, r"ePIC 26.12.1 $\Upsilon \to \tau^{+}\tau^{-}$ Signal, Dilepton Feed-In, and Background Landscape", fontsize=14.8, weight="bold", color="#111827")
    fig.text(0.04, 0.908, r"9 x 275 GeV $ep$ (high-acceptance IP6 optics, $\mathcal{L} = 2.5\;\mathrm{fb}^{-1}$)   ·   All 16 processes validated through Geant4 + EICrecon RNTuple", fontsize=10.3, color="#374151")
    fig.text(0.04, 0.875, r"Non-resonant $\gamma^{*}\gamma^{*}\to\tau^{+}\tau^{-}$ exceeds signal by 144x in $\sigma$ (123x in 2-prong ditau_kin) before double-tagged recoil-mass selection", fontsize=9.7, weight="bold", color="#8B3A0E")

    y_pos = np.arange(len(rows))[::-1]
    labels = [r[0] for r in rows]
    sigmas = [r[1] for r in rows]
    colors = [r[6] for r in rows]

    ax1.barh(y_pos, sigmas, height=0.66, color=colors, alpha=0.85)
    ax1.set_xscale("log")
    ax1.set_xlim(1e-2, 1e9)
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(labels, fontsize=9.6)
    ax1.set_xlabel(r"Generated cross section $\sigma$ (or $\sigma\cdot\mathcal{B}$) [pb]")
    ax1.set_title("(a) Production cross section [pb]", loc="left", weight="bold")
    for yp, sv in zip(y_pos, sigmas):
        ax1.text(sv * 1.35, yp, f"{sv:.3g} pb", va="center", ha="left", fontsize=8.3, color="#1F2937")

    tot_y = [max(0.2, r[2]) for r in rows]
    kin_y = [max(0.2, r[3]) for r in rows]
    ptag_y = [max(0.2, r[4]) for r in rows]
    dt_y = [max(0.2, r[5]) for r in rows]

    ax2.barh(y_pos + 0.22, tot_y, height=0.20, color="#CBD5E1", label="Total produced ($2.5\\,\\mathrm{fb}^{-1}$)")
    ax2.barh(y_pos + 0.02, kin_y, height=0.20, color="#F59E0B", label="2-prong ditau kinematics ($m_{\\mathrm{vis}}\\in[1.5,8.5]$ GeV)")
    ax2.barh(y_pos - 0.18, ptag_y, height=0.20, color="#0072B2", label="Ditau kinematics + Roman-Pot $p'$ tag")
    for yp, r in zip(y_pos, rows):
        if r[5] > 0:
            ax2.plot(r[5], yp - 0.18, marker="*", markersize=10, color="#DC2626", zorder=6)
    ax2.plot([], [], marker="*", ls="none", markersize=10, color="#DC2626", label=r"Surviving double-tag $M_{\mathrm{recoil}}\in[8.5,11]$ GeV")
    ax2.set_xscale("log")
    ax2.set_xlim(0.18, 2e11)
    ax2.set_xlabel(r"Expected events at $\mathcal{L} = 2.5\;\mathrm{fb}^{-1}$ (bars at 0.2 indicate 0 pilot survivors)")
    ax2.set_title("(b) Reconstructed yield progression across selections", loc="left", weight="bold")
    ax2.legend(loc="lower right", fontsize=8.5)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)


def plot_overview_upsilon_dilepton_feedin(
    osdf_ee_reco: Dict[str, Dict[str, Any]],
    mumu_reco: Dict[str, Dict[str, Any]],
    ref_sig_reco: Dict[str, Any],
    summary: Dict[str, Any],
    out_path: Path,
) -> None:
    """Overview 2: Direct Upsilon(1S,2S,3S) -> e+e- (26.12.0 OSDF) vs mu+mu- (26.12.1) feed-in into ditau."""
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 8.4))
    fig.subplots_adjust(top=0.82, bottom=0.09, left=0.07, right=0.97, hspace=0.34, wspace=0.24)

    fig.text(0.07, 0.945, r"Direct Resonant Dilepton Feed-In: $\Upsilon(1\mathrm{S},2\mathrm{S},3\mathrm{S}) \to e^{+}e^{-}$ vs $\mu^{+}\mu^{-}$", fontsize=14.6, weight="bold", color="#111827")
    fig.text(0.07, 0.907, r"Live 26.12.0 OSDF $\Upsilon\to e^{+}e^{-}$ (9 x 1,000 RECO events) + 26.12.1 $\Upsilon\to\mu^{+}\mu^{-}$ pilots vs 26.12.1 $\Upsilon(1\mathrm{S})\to\tau^{+}\tau^{-}$ signal", fontsize=10.2, color="#374151")
    fig.text(0.07, 0.874, r"Tracker bremsstrahlung + ECAL cluster loss feeds 1.2% (ee) and 4.8% (eh) of $\Upsilon(1\mathrm{S})\to e^{+}e^{-}$ into ditau_kin; $\Upsilon\to\mu^{+}\mu^{-}$ has 0/100 feed-in", fontsize=9.6, weight="bold", color="#8B3A0E")

    # (a) Reconstructed 2-prong m_vis (log y) at 9x275-hiacc
    ax = axes[0, 0]
    bins_m = np.linspace(0.5, 11.5, 45)
    ax.axvspan(1.5, 8.5, color="#FDE68A", alpha=0.40, label="Ditau window [1.5, 8.5] GeV")
    for st_key, col, lbl in [
        ("Upsilon1S_ee_9x275-hiacc", "#0072B2", r"26.12.0 $\Upsilon(1\mathrm{S})\to e^{+}e^{-}$ (N=1000)"),
        ("Upsilon2S_ee_9x275-hiacc", "#D55E00", r"26.12.0 $\Upsilon(2\mathrm{S})\to e^{+}e^{-}$ (N=1000)"),
        ("Upsilon3S_ee_9x275-hiacc", "#009E73", r"26.12.0 $\Upsilon(3\mathrm{S})\to e^{+}e^{-}$ (N=1000)"),
    ]:
        ax.hist(osdf_ee_reco[st_key]["mvis"], bins=bins_m, density=True, histtype="step", lw=1.7, color=col, label=lbl)
    mumu_all = np.concatenate([mumu_reco[k]["mvis"] for k in ("Upsilon1S_mumu_9x275-hiacc", "Upsilon2S_mumu_9x275-hiacc", "Upsilon3S_mumu_9x275-hiacc")])
    ax.hist(mumu_all, bins=bins_m, density=True, histtype="step", lw=1.8, ls="--", color="#7C3AED", label=r"26.12.1 $\Upsilon(1,2,3\mathrm{S})\to\mu^{+}\mu^{-}$")
    ax.hist(ref_sig_reco["mvis"], bins=bins_m, density=True, color="#111827", alpha=0.20, edgecolor="#111827", lw=1.3, label=r"26.12.1 $\Upsilon(1\mathrm{S})\to\tau^{+}\tau^{-}$ signal")
    ax.set_yscale("log")
    ax.set_ylim(8e-4, 4.0)
    ax.set_xlabel(r"Reconstructed 2-prong visible mass $m_{\mathrm{vis}}$ [GeV]")
    ax.set_ylabel("Normalized density (log scale)")
    ax.set_title(r"(a) Radiative $e^{+}e^{-}$ tail vs $\mu^{+}\mu^{-}$ & $\tau^{+}\tau^{-}$", loc="left", weight="bold")
    ax.legend(loc="upper left", fontsize=8.0)

    # (b) Track E_ECAL / p distributions
    ax = axes[0, 1]
    bins_ep = np.linspace(0.0, 1.5, 46)
    ax.axvspan(0.70, 1.30, color="#DBEAFE", alpha=0.5, label="Electron ID $0.70 \\leq E/p \\leq 1.30$")
    ax.hist(np.clip(osdf_ee_reco["Upsilon1S_ee_9x275-hiacc"]["ep"], 0, 1.5), bins=bins_ep, density=True, histtype="step", lw=1.8, color="#0072B2", label=r"$\Upsilon(1\mathrm{S})\to e^{+}e^{-}$ tracks")
    ax.hist(np.clip(mumu_reco["Upsilon1S_mumu_9x275-hiacc"]["ep"], 0, 1.5), bins=bins_ep, density=True, histtype="step", lw=1.8, color="#7C3AED", label=r"$\Upsilon(1\mathrm{S})\to\mu^{+}\mu^{-}$ tracks")
    ax.hist(np.clip(ref_sig_reco["ep"], 0, 1.5), bins=bins_ep, density=True, color="#111827", alpha=0.22, edgecolor="#111827", lw=1.3, label=r"$\Upsilon(1\mathrm{S})\to\tau^{+}\tau^{-}$ tracks")
    ax.set_yscale("log")
    ax.set_ylim(1e-2, 18.0)
    ax.set_xlabel(r"Matched central track $E_{\mathrm{ECAL}} / p$")
    ax.set_ylabel("Normalized track density")
    ax.set_title(r"(b) Track $E_{\mathrm{ECAL}}/p$ and $e \to h$ cluster-loss tail", loc="left", weight="bold")
    ax.legend(loc="upper right", fontsize=8.2)

    # (c) Acoplanarity log10(A_phi)
    ax = axes[1, 0]
    bins_aco = np.linspace(-4.5, 0.0, 34)
    ax.axvline(-2.0, color="#B91C1C", ls="--", lw=1.3, label=r"Cut $A_{\phi} > 0.01$")
    ax.hist(np.log10(osdf_ee_reco["Upsilon1S_ee_9x275-hiacc"]["aco"]), bins=bins_aco, density=True, histtype="step", lw=1.8, color="#0072B2", label=r"$\Upsilon(1\mathrm{S})\to e^{+}e^{-}$")
    ax.hist(np.log10(mumu_reco["Upsilon1S_mumu_9x275-hiacc"]["aco"]), bins=bins_aco, density=True, histtype="step", lw=1.8, color="#7C3AED", label=r"$\Upsilon(1\mathrm{S})\to\mu^{+}\mu^{-}$")
    ax.hist(np.log10(ref_sig_reco["aco"]), bins=bins_aco, density=True, color="#111827", alpha=0.24, edgecolor="#111827", lw=1.4, label=r"$\Upsilon(1\mathrm{S})\to\tau^{+}\tau^{-}$ signal")
    ax.set_xlabel(r"$\log_{10}(A_{\phi} = 1 - |\Delta\phi|/\pi)$")
    ax.set_ylabel("Normalized density")
    ax.set_title(r"(c) Pair acoplanarity $A_{\phi}$ (neutrino recoil vs elastic)", loc="left", weight="bold")
    ax.legend(loc="upper left", fontsize=8.3)

    # (d) Expected ee & eh feed-in yields across all 9 OSDF Upsilon->ee datasets vs 9x275-hiacc signal
    ax = axes[1, 1]
    ee_keys = [
        "Upsilon1S_ee_9x130",
        "Upsilon2S_ee_9x130",
        "Upsilon3S_ee_9x130",
        "Upsilon1S_ee_9x275-hiacc",
        "Upsilon2S_ee_9x275-hiacc",
        "Upsilon3S_ee_9x275-hiacc",
        "Upsilon1S_ee_9x275-hidiv",
        "Upsilon2S_ee_9x275-hidiv",
        "Upsilon3S_ee_9x275-hidiv",
    ]
    short_lbls = ["1S\n9x130", "2S\n9x130", "3S\n9x130", "1S\nhiacc", "2S\nhiacc", "3S\nhiacc", "1S\nhidiv", "2S\nhidiv", "3S\nhidiv"]
    ee_dict = summary["existing_26_12_0_upsilon_ee_feedin"]
    y_ee = [ee_dict[k]["expected_yields_at_lumi"]["ditau_kin_ee_feedin"] for k in ee_keys]
    y_eh = [ee_dict[k]["expected_yields_at_lumi"]["ditau_kin_eh_feedin"] for k in ee_keys]
    x = np.arange(len(ee_keys))
    ax.bar(x - 0.18, y_ee, width=0.34, color="#0072B2", label=r"$ee \to \tau\tau(ee)$ feed-in")
    ax.bar(x + 0.18, y_eh, width=0.34, color="#D55E00", label=r"$ee \to \tau\tau(eh)$ mis-ID feed-in")
    sig_scale = summary["reference_signal_26_12_1_ditau"]["visible_sigma_pb"] * 2500.0 / 1000.0
    sig_ee = summary["reference_signal_26_12_1_ditau"]["counts"]["ditau_kin_ee"] * sig_scale
    sig_eh = summary["reference_signal_26_12_1_ditau"]["counts"]["ditau_kin_eh"] * sig_scale
    ax.axhline(sig_ee, color="#0072B2", ls=":", lw=1.3, label=f"$\\Upsilon(1\\mathrm{{S}})\\to\\tau\\tau(ee)$ sig ({sig_ee:.1f} @ 2.5/fb)")
    ax.axhline(sig_eh, color="#D55E00", ls="--", lw=1.3, label=f"$\\Upsilon(1\\mathrm{{S}})\\to\\tau\\tau(eh)$ sig ({sig_eh:.1f} @ 2.5/fb)")
    ax.set_xticks(x)
    ax.set_xticklabels(short_lbls, fontsize=8.4)
    ax.set_ylabel("Expected feed-in events\n(10/fb at 9x130; 2.5/fb at 9x275)")
    ax.set_title(r"(d) Quantified $\Upsilon(1,2,3\mathrm{S})\to e^{+}e^{-}$ feed-in vs signal", loc="left", weight="bold")
    ax.legend(loc="upper right", fontsize=7.9)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)


def plot_overview_gg_ditau_continuum(
    truth_by_id: Dict[str, Dict[str, Any]],
    reco_by_id: Dict[str, Dict[str, Any]],
    meta_by_id: Dict[str, Dict[str, Any]],
    ref_sig_reco: Dict[str, Any],
    summary: Dict[str, Any],
    out_path: Path,
) -> None:
    """Overview 3: Non-resonant ep -> e'p' gamma* gamma* -> e'p' tau+ tau- vs resonant Upsilon(1S) -> tau+ tau-."""
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 8.4))
    fig.subplots_adjust(top=0.82, bottom=0.09, left=0.07, right=0.97, hspace=0.34, wspace=0.24)

    fig.text(0.07, 0.945, r"Irreducible Non-Resonant Two-Photon Continuum: $ep \to e'p'\gamma^{*}\gamma^{*} \to e'p'\tau^{+}\tau^{-}$", fontsize=14.6, weight="bold", color="#111827")
    fig.text(0.07, 0.907, r"CepGen LPAIR exact 4-body Vermaseren QED + Pythia 8.316 $\tau$ decays + 26.12.1 npsim/EICrecon RNTuple ($Q^{2}_{e} \in [0, 1]\;\mathrm{GeV}^{2}$)", fontsize=10.2, color="#374151")
    fig.text(0.07, 0.874, r"$\sigma = 33.14$ pb at 9x275 (20.89 pb at 9x130): dominates 144x before tagging, suppressed >93–99% by double-tagged recoil mass", fontsize=9.6, weight="bold", color="#8B3A0E")

    # (a) Luminosity-weighted truth recoil-mass spectrum at 9x275 (2.5 fb^-1): continuum vs resonant Upsilon(1S)->tautau
    ax = axes[0, 0]
    bins_r = np.linspace(3.0, 16.0, 40)
    ax.axvspan(8.5, 11.0, color="#FDE68A", alpha=0.45, label=r"Wide $\Upsilon$ recoil window [8.5, 11] GeV")
    gg_hi = truth_by_id["gg_ditau_continuum_9x275-hiacc"]["mrec"]
    w_gg_hi = np.full(len(gg_hi), meta_by_id["gg_ditau_continuum_9x275-hiacc"]["cross_section_pb"] * 2500.0 / max(1, len(gg_hi)))
    gg_m6 = truth_by_id["gg_ditau_m6up_9x275-hiacc"]["mrec"]
    w_gg_m6 = np.full(len(gg_m6), meta_by_id["gg_ditau_m6up_9x275-hiacc"]["cross_section_pb"] * 2500.0 / max(1, len(gg_m6)))
    # Resonant Upsilon(1S)->tautau truth recoil shape (same coherent kinematics as Upsilon1S_mumu scaled to B_tautau)
    y1s_mrec = truth_by_id["Upsilon1S_mumu_9x275-hiacc"]["mrec"]
    w_y1s = np.full(len(y1s_mrec), summary["reference_signal_26_12_1_ditau"]["visible_sigma_pb"] * 2500.0 / max(1, len(y1s_mrec)))

    ax.hist(np.clip(gg_hi, 3.0, 16.0), bins=bins_r, weights=w_gg_hi, histtype="step", lw=1.9, color="#D55E00", label=r"$\gamma^{*}\gamma^{*}\to\tau\tau$ ($M\geq 2m_{\tau}$, 82.8k ev)")
    ax.hist(np.clip(gg_m6, 3.0, 16.0), bins=bins_r, weights=w_gg_m6, histtype="step", lw=1.7, ls="--", color="#F97316", label=r"$\gamma^{*}\gamma^{*}\to\tau\tau$ ($M\geq 6$ GeV, 32.7k ev)")
    ax.hist(np.clip(y1s_mrec, 3.0, 16.0), bins=bins_r, weights=w_y1s, color="#0072B2", alpha=0.35, edgecolor="#0072B2", lw=1.6, label=r"Resonant $\Upsilon(1\mathrm{S})\to\tau\tau$ (574 ev)")
    ax.set_yscale("log")
    ax.set_ylim(5.0, 5e4)
    ax.set_xlabel(r"Truth recoil mass $M_{\mathrm{recoil}} = \sqrt{(k+P-k'-P')^{2}}$ [GeV]")
    ax.set_ylabel(r"Expected events / 0.33 GeV ($2.5\;\mathrm{fb}^{-1}$)")
    ax.set_title(r"(a) Continuum dominance vs $\Upsilon(1\mathrm{S})$ recoil peak", loc="left", weight="bold")
    ax.legend(loc="upper right", fontsize=8.1)

    # (b) 9x275 vs 9x130 differential d(sigma)/dM_recoil [pb/GeV]
    ax = axes[0, 1]
    bw = bins_r[1] - bins_r[0]
    for sid, col, lbl in [
        ("gg_ditau_continuum_9x275-hiacc", "#0072B2", r"9x275 GeV ($\sigma = 33.14$ pb)"),
        ("gg_ditau_continuum_9x130", "#D55E00", r"9x130 GeV ($\sigma = 20.89$ pb)"),
        ("gg_ditau_m6up_9x275-hiacc", "#009E73", r"9x275 GeV $M_{\tau\tau}\geq 6$ GeV ($13.07$ pb)"),
    ]:
        mr = truth_by_id[sid]["mrec"]
        wt = np.full(len(mr), meta_by_id[sid]["cross_section_pb"] / (max(1, len(mr)) * bw))
        ax.hist(np.clip(mr, 3.0, 16.0), bins=bins_r, weights=wt, histtype="step", lw=1.8, color=col, label=lbl)
    ax.axvspan(8.5, 11.0, color="#FDE68A", alpha=0.35)
    ax.set_yscale("log")
    ax.set_xlabel(r"Two-photon invariant mass $M_{\tau\tau} \approx M_{\mathrm{recoil}}$ [GeV]")
    ax.set_ylabel(r"$\mathrm{d}\sigma / \mathrm{d}M_{\tau\tau}$ [pb / GeV]")
    ax.set_title(r"(b) Two-photon $\tau^{+}\tau^{-}$ mass spectrum (9x275 vs 9x130)", loc="left", weight="bold")
    ax.legend(loc="upper right", fontsize=8.3)

    # (c) Reconstructed 26.12.1 2-prong visible mass m_vis comparison
    ax = axes[1, 0]
    bins_v = np.linspace(0.0, 9.5, 22)
    ax.axvspan(1.5, 8.5, color="#DBEAFE", alpha=0.45, label="Ditau $m_{\\mathrm{vis}}\\in[1.5,8.5]$ GeV")
    ax.hist(ref_sig_reco["mvis"], bins=bins_v, density=True, color="#111827", alpha=0.23, edgecolor="#111827", lw=1.4, label=r"26.12.1 $\Upsilon(1\mathrm{S})\to\tau\tau$ RECO")
    gg_reco_comb = np.concatenate([reco_by_id["gg_ditau_continuum_9x275-hiacc"]["mvis"], reco_by_id["gg_ditau_continuum_9x130"]["mvis"]])
    ax.hist(gg_reco_comb, bins=bins_v, density=True, histtype="step", lw=1.9, color="#D55E00", label=r"26.12.1 $\gamma^{*}\gamma^{*}\to\tau\tau$ RECO ($M\geq 2m_{\tau}$)")
    ax.hist(reco_by_id["gg_ditau_m6up_9x275-hiacc"]["mvis"], bins=bins_v, density=True, histtype="step", lw=1.8, ls="--", color="#009E73", label=r"26.12.1 $\gamma^{*}\gamma^{*}\to\tau\tau$ RECO ($M\geq 6$ GeV)")
    ax.set_xlabel(r"26.12.1 EICrecon 2-prong visible mass $m_{\mathrm{vis}}$ [GeV]")
    ax.set_ylabel("Normalized shape")
    ax.set_title(r"(c) Reconstructed visible mass $m_{\mathrm{vis}}$ (soft continuum vs $\Upsilon$)", loc="left", weight="bold")
    ax.legend(loc="upper right", fontsize=8.1)

    # (d) Reconstructed ditau subchannel composition (26.12.1 signal vs gg->tautau pilots)
    ax = axes[1, 1]
    chans = ["$ee$", "$eh$", "$\\mu\\mu$", "$\\mu h$", "$hh$", "4-prong\n($1\\times 3$)"]
    sig_c = summary["reference_signal_26_12_1_ditau"]["counts"]
    sig_tot = max(1, sig_c["ditau_kin_all_2prong"] + sig_c["four_prong_zero_charge"])
    sig_pct = [100.0 * sig_c[k] / sig_tot for k in ("ditau_kin_ee", "ditau_kin_eh", "ditau_kin_mumu", "ditau_kin_muh", "ditau_kin_hh", "four_prong_zero_charge")]

    gg_keys = ("gg_ditau_continuum_9x275-hiacc", "gg_ditau_continuum_9x130", "gg_ditau_m6up_9x275-hiacc")
    gg_sums = [
        sum(reco_by_id[g]["counts"][k] for g in gg_keys)
        for k in ("kin_ee", "kin_eh", "kin_mumu", "kin_muh", "kin_hh", "four_prong")
    ]
    gg_tot = max(1, sum(gg_sums))
    gg_pct = [100.0 * v / gg_tot for v in gg_sums]

    x = np.arange(len(chans))
    ax.bar(x - 0.18, sig_pct, width=0.34, color="#111827", alpha=0.82, label=r"26.12.1 $\Upsilon(1\mathrm{S})\to\tau\tau$ RECO")
    ax.bar(x + 0.18, gg_pct, width=0.34, color="#D55E00", alpha=0.85, label=r"26.12.1 $\gamma^{*}\gamma^{*}\to\tau\tau$ pilots RECO")
    ax.set_xticks(x)
    ax.set_xticklabels(chans)
    ax.set_ylabel("Share of selected ditau topologies [%]")
    ax.set_title("(d) Reconstructed $\\tau\\tau$ final-state topology mix", loc="left", weight="bold")
    ax.legend(loc="upper left", fontsize=8.4)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)


def plot_overview_hadronic_photoprod_dis(
    truth_by_id: Dict[str, Dict[str, Any]],
    reco_by_id: Dict[str, Dict[str, Any]],
    out_path: Path,
) -> None:
    """Overview 4: Coherent vector mesons, multi-pion photoproduction, and low-Q2 DIS backgrounds."""
    fig, axes = plt.subplots(2, 2, figsize=(13.4, 8.5))
    fig.subplots_adjust(top=0.82, bottom=0.09, left=0.07, right=0.97, hspace=0.35, wspace=0.24)

    fig.text(0.07, 0.945, r"Exclusive Vector Mesons, Multi-Pion Photoproduction, and Low-$Q^{2}$ DIS Backgrounds", fontsize=14.5, weight="bold", color="#111827")
    fig.text(0.07, 0.907, r"9 x 275 GeV (hiacc) ePIC 26.12.1 validation: $\rho^{0},\,\omega,\,\phi,\,J/\psi,\,\psi(2\mathrm{S})$, intact-$p$ diffractive multi-$\pi$, inclusive photoprod, low-$Q^{2}$ DIS", fontsize=10.0, color="#374151")
    fig.text(0.07, 0.874, r"Coherent VMs have 0% overlap with $M_{\mathrm{recoil}} \in [8.5, 11]$ GeV; proton breakup eliminates Roman-Pot tags in inclusive photoproduction & DIS", fontsize=9.6, weight="bold", color="#8B3A0E")

    # (a) Truth recoil mass distributions across hadronic/photoproduction/DIS channels
    ax = axes[0, 0]
    bins_r = np.linspace(0.0, 16.0, 41)
    ax.axvspan(8.5, 11.0, color="#FDE68A", alpha=0.48, label=r"$\Upsilon$ recoil [8.5, 11] GeV")
    for sid, col, ls, lbl in [
        ("rho0_pipi_9x275-hiacc", "#0072B2", "-", r"$\rho^{0}(770)\to\pi^{+}\pi^{-}$ (0%)"),
        ("omega_incl_9x275-hiacc", "#009E73", "-", r"$\omega(782)+\phi(1020)$ (0%)"),
        ("Jpsi_incl_9x275-hiacc", "#D55E00", "-", r"$J/\psi(1\mathrm{S})$ (0%)"),
        ("psi2S_incl_9x275-hiacc", "#E11D48", "-", r"$\psi(2\mathrm{S})$ (0%)"),
        ("diffractive_multipion_9x275-hiacc", "#7C3AED", "--", r"Intact-$p$ diffractive multi-$\pi$ (5.0%)"),
        ("lowQ2_DIS_9x275-hiacc", "#111827", ":", r"Low-$Q^{2}$ NC DIS (6.4%)"),
    ]:
        mr = truth_by_id[sid]["mrec"]
        if sid == "omega_incl_9x275-hiacc":
            mr = np.concatenate([mr, truth_by_id["phi_incl_9x275-hiacc"]["mrec"]])
        if len(mr) > 0:
            ax.hist(np.clip(mr, 0.0, 16.0), bins=bins_r, density=True, histtype="step", lw=1.7, ls=ls, color=col, label=lbl)
    ax.set_yscale("log")
    ax.set_ylim(2e-3, 4.0)
    ax.set_xlabel(r"Truth recoil mass $\sqrt{(k+P-k'-P')^{2}}$ [GeV]")
    ax.set_ylabel("Normalized density (log scale)")
    ax.set_title(r"(a) Truth recoil mass separation from $\Upsilon$ window", loc="left", weight="bold")
    ax.legend(loc="upper right", fontsize=7.9)

    # (b) Central charged prong multiplicity N_chg across hadronic backgrounds
    ax = axes[0, 1]
    bins_n = np.arange(-0.5, 13.5, 1.0)
    for sid, col, ls, lbl in [
        ("rho0_pipi_9x275-hiacc", "#0072B2", "-", r"$\rho^{0}\to\pi^{+}\pi^{-}$"),
        ("psi2S_incl_9x275-hiacc", "#E11D48", "-", r"$\psi(2\mathrm{S})\to\mathrm{incl}$ (24% 4-prong)"),
        ("diffractive_multipion_9x275-hiacc", "#7C3AED", "-", r"Intact-$p$ diffractive multi-$\pi$"),
        ("photoprod_multipion_9x275-hiacc", "#D55E00", "--", r"Inclusive/diffractive multi-$\pi$"),
        ("lowQ2_DIS_9x275-hiacc", "#111827", ":", r"Low-$Q^{2}$ NC DIS"),
    ]:
        ax.hist(np.clip(truth_by_id[sid]["nchg"], 0, 12), bins=bins_n, density=True, histtype="step", lw=1.8, ls=ls, color=col, label=lbl)
    ax.axvline(2.0, color="#1D4ED8", ls=":", lw=1.1)
    ax.axvline(4.0, color="#7C3AED", ls=":", lw=1.1)
    ax.set_xticks(range(0, 13, 2))
    ax.set_xlabel(r"Central charged prongs $N_{\mathrm{chg}}$ ($|\eta|<3.5,\,p_{T}>0.15$ GeV)")
    ax.set_ylabel("Event fraction")
    ax.set_title("(b) Central charged multiplicity (2-prong & 4-prong feed-in)", loc="left", weight="bold")
    ax.legend(loc="upper right", fontsize=8.0)

    # (c) 26.12.1 RECO 2-prong visible mass m_vis for hadronic & charmonium backgrounds
    ax = axes[1, 0]
    bins_v = np.linspace(0.0, 6.0, 31)
    ax.axvspan(1.5, 6.0, color="#DBEAFE", alpha=0.42, label="Ditau $m_{\\mathrm{vis}} \\geq 1.5$ GeV")
    for sid, col, lbl in [
        ("rho0_pipi_9x275-hiacc", "#0072B2", r"26.12.1 RECO $\rho^{0}\to\pi^{+}\pi^{-}$"),
        ("Jpsi_mumu_9x275-hiacc", "#D55E00", r"26.12.1 RECO $J/\psi\to\mu^{+}\mu^{-}$"),
        ("psi2S_incl_9x275-hiacc", "#E11D48", r"26.12.1 RECO $\psi(2\mathrm{S})\to\mathrm{incl}$"),
        ("diffractive_multipion_9x275-hiacc", "#7C3AED", r"26.12.1 RECO diffractive multi-$\pi$ + DIS"),
    ]:
        mv = reco_by_id[sid]["mvis"]
        if sid == "diffractive_multipion_9x275-hiacc":
            mv = np.concatenate([mv, reco_by_id["lowQ2_DIS_9x275-hiacc"]["mvis"], reco_by_id["photoprod_multipion_9x275-hiacc"]["mvis"]])
        if len(mv) > 0:
            ax.hist(np.clip(mv, 0.0, 6.0), bins=bins_v, histtype="step", lw=1.8, color=col, label=f"{lbl} (N={len(mv)})")
    ax.set_xlabel(r"26.12.1 EICrecon 2-prong visible mass $m_{\mathrm{vis}}$ [GeV]")
    ax.set_ylabel("Reconstructed pilot events")
    ax.set_title(r"(c) Reconstructed 2-prong $m_{\mathrm{vis}}$ ($\rho^{0}$ below threshold; $J/\psi$ inside)", loc="left", weight="bold")
    ax.legend(loc="upper right", fontsize=8.0)

    # (d) 26.12.1 RECO step-by-step survival fractions across all 9 hadronic/photoprod/DIS channels
    ax = axes[1, 1]
    had_sids = [
        ("rho0_pipi_9x275-hiacc", "$\\rho^0$"),
        ("omega_incl_9x275-hiacc", "$\\omega$"),
        ("phi_incl_9x275-hiacc", "$\\phi$"),
        ("Jpsi_mumu_9x275-hiacc", "$J/\\psi_{\\mu\\mu}$"),
        ("Jpsi_incl_9x275-hiacc", "$J/\\psi_{\\mathrm{in}}$"),
        ("psi2S_incl_9x275-hiacc", "$\\psi(2\\mathrm{S})$"),
        ("diffractive_multipion_9x275-hiacc", "Diff\n$n\\pi$"),
        ("photoprod_multipion_9x275-hiacc", "Incl\n$\\gamma p$"),
        ("lowQ2_DIS_9x275-hiacc", "Low-$Q^2$\nDIS"),
    ]
    x = np.arange(len(had_sids))
    p_frac = [100.0 * reco_by_id[s]["counts"]["ptag"] / 20.0 for s, _ in had_sids]
    k_frac = [100.0 * reco_by_id[s]["counts"]["ditau_kin"] / 20.0 for s, _ in had_sids]
    dt_frac = [100.0 * reco_by_id[s]["counts"]["ditau_kin_dt_recoil"] / 20.0 for s, _ in had_sids]

    ax.bar(x - 0.24, p_frac, width=0.23, color="#0072B2", label="Roman-Pot / Off-Mom $p'$ tag")
    ax.bar(x, k_frac, width=0.23, color="#D55E00", label="2-prong ditau kinematics")
    ax.bar(x + 0.24, dt_frac, width=0.23, color="#DC2626", label=r"Ditau kin + DT $\Upsilon$ recoil (all 0%)")
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl in had_sids], fontsize=8.4)
    ax.set_ylim(0, 100)
    ax.set_ylabel("26.12.1 RECO survival [%] (N=20/sample)")
    ax.set_title("(d) Proton-tag, ditau-kinematics & recoil-mass survival", loc="left", weight="bold")
    ax.legend(loc="upper right", fontsize=8.1)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work-root", type=Path, default=DEFAULT_WORK_ROOT)
    parser.add_argument("--summary-json", type=Path, default=DEFAULT_SUMMARY_JSON)
    parser.add_argument("--docs-plot-dir", type=Path, default=DEFAULT_DOCS_PLOT_DIR)
    parser.add_argument("--osdf-events", type=int, default=1000, help="Events to stream for OSDF overview histograms")
    args = parser.parse_args(argv)

    configure_style()

    work_root = args.work_root.resolve()
    docs_dir = args.docs_plot_dir.resolve()
    per_sample_dir = work_root / "plots" / "per_sample"
    proc_dir = docs_dir / "processes"

    summary = json.loads(args.summary_json.resolve().read_text(encoding="utf-8"))
    catalog_by_id = {s["id"]: s for s in get_pilot_samples()}

    meta_by_id: Dict[str, Dict[str, Any]] = {}
    truth_by_id: Dict[str, Dict[str, Any]] = {}
    reco_by_id: Dict[str, Dict[str, Any]] = {}

    for sid, sample in catalog_by_id.items():
        mp = work_root / "samples" / sid / "pilot_meta.json"
        if not mp.is_file():
            raise FileNotFoundError(f"Missing pilot_meta.json for {sid}: {mp}")
        meta = json.loads(mp.read_text(encoding="utf-8"))
        meta_by_id[sid] = meta
        truth_by_id[sid] = extract_truth_arrays(Path(meta["abconv_tree"]), sample["setting"])
        if meta.get("simreco_completed"):
            reco_by_id[sid] = extract_reco_arrays(meta["reco_rntuple"], sample["setting"])

    # Stream (or reuse cached) reference 26.12.1 Upsilon(1S)->tautau signal and 9x275-hiacc 26.12.0 OSDF Upsilon(1S,2S,3S)->ee shapes
    cache_path = work_root / "plots" / f"osdf_reco_cache_{args.osdf_events}.json"
    if cache_path.is_file():
        cached = json.loads(cache_path.read_text(encoding="utf-8"))
        ref_sig_reco = {
            k: (v if k == "counts" else np.array(v))
            for k, v in cached["ref_sig_reco"].items()
        }
        osdf_ee_reco = {
            ek: {k: (v if k == "counts" else np.array(v)) for k, v in ev.items()}
            for ek, ev in cached["osdf_ee_reco"].items()
        }
    else:
        ref_url = (
            f"{OSDF_HTTPS_BASE}/exclusive-Upsilon1S-hiacc-Ditau/FILE/"
            "eic_slight_Upsilon1S_9To275_ip6_hiacc_275x10_0/plain/RECO/"
            "eic_slight_Upsilon1S_9To275_ip6_hiacc_275x10_0.0012.eicrecon.edm4eic.rnt.root"
        )
        print("Streaming 26.12.1 Upsilon(1S)->tautau reference signal RNTuple...", flush=True)
        ref_sig_reco = extract_reco_arrays(ref_url, "9x275-hiacc", max_events=args.osdf_events)

        osdf_ee_reco = {}
        for ee_key in ("Upsilon1S_ee_9x275-hiacc", "Upsilon2S_ee_9x275-hiacc", "Upsilon3S_ee_9x275-hiacc"):
            url = upsilon_ee_chunk_url(ee_key, chunk=0, protocol="https")
            print(f"Streaming 26.12.0 OSDF {ee_key} RNTuple...", flush=True)
            osdf_ee_reco[ee_key] = extract_reco_arrays(url, EXISTING_UPSILON_EE_SAMPLES[ee_key]["setting"], max_events=args.osdf_events)
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cache_payload = {
            "ref_sig_reco": {k: (v if k == "counts" else v.tolist()) for k, v in ref_sig_reco.items()},
            "osdf_ee_reco": {
                ek: {k: (v if k == "counts" else v.tolist()) for k, v in ev.items()}
                for ek, ev in osdf_ee_reco.items()
            },
        }
        cache_path.write_text(json.dumps(cache_payload), encoding="utf-8")

    # 1. Generate all 49 individual per-sample 4-panel cards
    for sid, sample in catalog_by_id.items():
        plot_single_sample_card(
            sample=sample,
            meta=meta_by_id[sid],
            truth=truth_by_id[sid],
            reco=reco_by_id.get(sid),
            out_path=per_sample_dir / f"{sid}.png",
        )
    print(f"Wrote {len(catalog_by_id)} individual per-sample cards -> {per_sample_dir}", flush=True)

    # 2. Generate all 17 multi-setting + 26.12.1 RECO per-process 6-panel validation sheets
    for proc_key, proc_title, sids in PROCESS_GROUPS:
        plot_process_group_sheet(
            proc_key=proc_key,
            proc_title=proc_title,
            sample_ids=sids,
            catalog_by_id=catalog_by_id,
            meta_by_id=meta_by_id,
            truth_by_id=truth_by_id,
            reco_by_id=reco_by_id,
            ref_signal_reco=ref_sig_reco,
            out_path=proc_dir / f"{proc_key}.png",
        )
    print(f"Wrote {len(PROCESS_GROUPS)} per-process multi-setting validation sheets -> {proc_dir}", flush=True)

    # 3. Generate the 4 cross-sample physics overview validation figures
    plot_overview_cross_sections_and_cutflow(summary, docs_dir / "overview_cross_sections_and_cutflow.png")
    plot_overview_upsilon_dilepton_feedin(osdf_ee_reco, reco_by_id, ref_sig_reco, summary, docs_dir / "overview_upsilon_dilepton_feedin.png")
    plot_overview_gg_ditau_continuum(truth_by_id, reco_by_id, meta_by_id, ref_sig_reco, summary, docs_dir / "overview_gg_ditau_continuum.png")
    plot_overview_hadronic_photoprod_dis(truth_by_id, reco_by_id, docs_dir / "overview_hadronic_photoprod_dis.png")
    print(f"Wrote 4 cross-sample overview figures -> {docs_dir}", flush=True)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
