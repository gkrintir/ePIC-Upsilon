#!/usr/bin/env python3
"""Validate all 26.12.1 pilot samples and quantify Upsilon -> ee / mumu feed-in and backgrounds.

Runs inside eicweb/eic_xl:26.12.1-stable (auto-dispatches via Docker when invoked on host)
and writes a structured JSON summary plus Markdown report.
"""
import argparse
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
from typing import Any, Dict, List, Optional, Tuple

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from production.ditau_pilots.catalog import (
    BEAM_CONFIGS,
    EXISTING_UPSILON_EE_SAMPLES,
    OSDF_HTTPS_BASE,
    upsilon_ee_chunk_url,
)

DEFAULT_IMAGE = "eicweb/eic_xl:26.12.1-stable"
DEFAULT_WORK_ROOT = REPO_ROOT / "work" / "ditau_pilots"
DEFAULT_SUMMARY_JSON = REPO_ROOT / "analysis" / "data" / "ditau_pilots" / "pilot_validation_summary.json"
CHARGE_PDGS = {11, 13, 211, 321, 2212}


def in_epic_container() -> bool:
    return Path("/opt/detector/epic-26.12.1/bin/thisepic.sh").is_file() and shutil.which("eicrecon") is not None


def dispatch_via_docker(argv: List[str], image: str) -> int:
    cmd = [
        "docker",
        "run",
        "--rm",
        "-u",
        f"{os.getuid()}:{os.getgid()}",
        "-e",
        "HOME=/tmp",
        "-v",
        f"{REPO_ROOT}:{REPO_ROOT}",
        "-w",
        str(REPO_ROOT),
        image,
        "python3",
        str(Path(__file__).resolve()),
        "--inside-container",
        *argv,
    ]
    return subprocess.call(cmd)


def audit_abconv_tree(tree_path: Path, setting: str, expect_entries: Optional[int] = None) -> Dict[str, Any]:
    """Verify HepMC3 ROOT tree written by abconv: event count, crossing angle, Q2, W, recoil mass."""
    import awkward as ak
    import numpy as np
    import uproot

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

    if expect_entries is not None and n_entries != expect_entries:
        raise ValueError(f"{tree_path}: expected {expect_entries} entries, found {n_entries}")

    be = (pid == 11) & (st == 4)
    bp = (pid == 2212) & (st == 4)
    if not (bool(ak.all(ak.num(px[be]) == 1)) and bool(ak.all(ak.num(px[bp]) == 1))):
        raise ValueError(f"{tree_path}: expected exactly one status=4 beam e and beam p per event")

    k_px = ak.to_numpy(ak.flatten(px[be]))
    k_py = ak.to_numpy(ak.flatten(py[be]))
    k_pz = ak.to_numpy(ak.flatten(pz[be]))
    k_E = ak.to_numpy(ak.flatten(en[be]))
    P_px = ak.to_numpy(ak.flatten(px[bp]))
    P_py = ak.to_numpy(ak.flatten(py[bp]))
    P_pz = ak.to_numpy(ak.flatten(pz[bp]))
    P_E = ak.to_numpy(ak.flatten(en[bp]))
    xangle_mrad = float(np.mean(np.arctan2(P_px, P_pz)) * 1000.0)

    q2_vals: List[float] = []
    w_vals: List[float] = []
    mrec_vals: List[float] = []
    n_central_chg_list: List[int] = []

    for i in range(n_entries):
        pids_i = pid[i]
        sts_i = st[i]
        px_i = px[i]
        py_i = py[i]
        pz_i = pz[i]
        en_i = en[i]
        l1_i = links1[i]
        l2_i = links2[i]

        # Build p_1idx -> end_vertex and v_id -> outgoing p_1idx maps from HepMC3 links
        p_to_vend: Dict[int, int] = {}
        v_to_pout: Dict[int, List[int]] = {}
        for a, b in zip(l1_i, l2_i):
            ai, bi = int(a), int(b)
            if ai > 0 and bi < 0:
                p_to_vend[ai] = bi
            elif ai < 0 and bi > 0:
                v_to_pout.setdefault(ai, []).append(bi)

        # Trace beam electron (pid==11, status==4) through HepMC3 vertices to final scattered electron (status==1)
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
            # Fallback to most backward status=1 electron
            cand_e = [idx for idx in range(len(pids_i)) if int(pids_i[idx]) == 11 and int(sts_i[idx]) == 1]
            if cand_e:
                se_0idx = min(cand_e, key=lambda idx: float(pz_i[idx]))

        # Identify far-forward recoil proton (status==1, pid==2212, pz > 0.4 * pbeam)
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
            q2_ev = -(q_E**2 - q_px**2 - q_py**2 - q_pz**2)
            w2_ev = (
                (q_E + float(P_E[i])) ** 2
                - (q_px + float(P_px[i])) ** 2
                - (q_py + float(P_py[i])) ** 2
                - (q_pz + float(P_pz[i])) ** 2
            )
            q2_vals.append(max(0.0, q2_ev))
            w_vals.append(math.sqrt(max(0.0, w2_ev)))

            if rp_0idx is not None:
                dE = float(k_E[i]) + float(P_E[i]) - kp_E - float(en_i[rp_0idx])
                dpx = float(k_px[i]) + float(P_px[i]) - kp_px - float(px_i[rp_0idx])
                dpy = float(k_py[i]) + float(P_py[i]) - kp_py - float(py_i[rp_0idx])
                dpz = float(k_pz[i]) + float(P_pz[i]) - kp_pz - float(pz_i[rp_0idx])
                mrec_vals.append(math.sqrt(max(0.0, dE**2 - dpx**2 - dpy**2 - dpz**2)))

        # Count central final-state charged particles (|eta| < 3.5, pT > 0.15 GeV),
        # explicitly excluding the scattered beam electron and far-forward recoil proton.
        n_chg = 0
        for idx in range(len(pids_i)):
            if idx == se_0idx or idx == rp_0idx or int(sts_i[idx]) != 1:
                continue
            if abs(int(pids_i[idx])) not in CHARGE_PDGS:
                continue
            px_p, py_p, pz_p = float(px_i[idx]), float(py_i[idx]), float(pz_i[idx])
            pt_p = math.hypot(px_p, py_p)
            if pt_p <= 0.15:
                continue
            pmag = math.sqrt(px_p**2 + py_p**2 + pz_p**2)
            eta_p = 0.5 * math.log(max(pmag + pz_p, 1e-12) / max(pmag - pz_p, 1e-12))
            if abs(eta_p) < 3.5:
                n_chg += 1
        n_central_chg_list.append(n_chg)

    q2 = np.array(q2_vals, dtype=float)
    w = np.array(w_vals, dtype=float)
    mrec = np.array(mrec_vals, dtype=float)
    n_central_chg = np.array(n_central_chg_list, dtype=int)

    recoil_mass_median = round(float(np.median(mrec)), 4) if len(mrec) else None
    recoil_in_upsilon_frac = round(float(np.mean((mrec >= 8.5) & (mrec <= 11.0))), 4) if len(mrec) else None

    tau_mask = (np.abs(pid) == 15) & (st == 2)
    n_taus = int(ak.sum(ak.num(px[tau_mask])))

    return {
        "entries": n_entries,
        "beam_e_mean_GeV": round(float(np.mean(k_E)), 4),
        "beam_p_mean_GeV": round(float(np.mean(P_E)), 4),
        "proton_xangle_mrad": round(xangle_mrad, 2),
        "q2_min_GeV2": float(f"{float(np.min(q2)):.4e}") if len(q2) else 0.0,
        "q2_median_GeV2": float(f"{float(np.median(q2)):.4e}") if len(q2) else 0.0,
        "q2_max_GeV2": round(float(np.max(q2)), 4) if len(q2) else 0.0,
        "w_min_GeV": round(float(np.min(w)), 2) if len(w) else 0.0,
        "w_median_GeV": round(float(np.median(w)), 2) if len(w) else 0.0,
        "w_max_GeV": round(float(np.max(w)), 2) if len(w) else 0.0,
        "truth_recoil_mass_median_GeV": recoil_mass_median,
        "truth_recoil_in_8p5_11_frac": recoil_in_upsilon_frac,
        "mean_central_charged": round(float(np.mean(n_central_chg)), 3),
        "truth_2prong_frac": round(float(np.mean(n_central_chg == 2)), 4),
        "truth_4prong_frac": round(float(np.mean(n_central_chg == 4)), 4),
        "decayed_taus_total": n_taus,
    }


def analyze_reco_rntuple(
    source: str,
    setting: str,
    require_rntuple_check: bool = True,
    max_events: Optional[int] = None,
) -> Dict[str, Any]:
    """Evaluate reconstructed tracks, ECAL E/p, PID, proton/electron tags, and ditau feed-in cuts."""
    import awkward as ak
    import numpy as np
    import uproot

    beam_cfg = BEAM_CONFIGS[setting]
    pbeam = float(beam_cfg["pbeam_GeV"])
    ebeam = float(beam_cfg["ebeam_GeV"])

    storage_backend = "unknown"
    if require_rntuple_check and not source.startswith(("http://", "https://", "root://")):
        import ROOT

        tf = ROOT.TFile.Open(source)
        if not tf or tf.IsZombie():
            raise RuntimeError(f"Cannot open ROOT file: {source}")
        key = tf.GetKey("events")
        if not key:
            raise RuntimeError(f"Missing 'events' key in {source}")
        cls_name = key.GetClassName()
        storage_backend = "rntuple" if "RNTuple" in cls_name else "ttree"
        tf.Close()
        if storage_backend != "rntuple":
            raise RuntimeError(f"Expected RNTuple in {source}, found {cls_name}")

    with uproot.open(source) as f:
        # Collection ID table for ECAL track-cluster associations
        tables = f["podio_metadata"]["events___CollectionTypeInfo"].array(entry_stop=1).to_list()
        col_ids = {row["name"]: int(row["collectionID"]) for row in tables[0]}
        central_trk_cid = col_ids.get("CentralCKFTracks", -1)

        compact_xml = ""
        if "runs" in f and "GPStringKeys" in f["runs"]:
            rkeys = f["runs"]["GPStringKeys"].array(entry_stop=1).to_list()[0]
            rvals = f["runs"]["GPStringValues"].array(entry_stop=1).to_list()[0]
            rmap = dict(zip(rkeys, rvals))
            if "compactFile" in rmap and rmap["compactFile"]:
                compact_xml = str(rmap["compactFile"][0])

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

        # Truth tau decay topology verification if MCParticles contain decayed taus
        mc_pdg = ev["MCParticles.PDG"].array(entry_stop=stop)
        mc_st = ev["MCParticles.generatorStatus"].array(entry_stop=stop)
        n_mc_taus = int(ak.sum(ak.num(mc_pdg[(np.abs(mc_pdg) == 15) & (mc_st == 2)])))

    counts = {
        "events": stop,
        "has_proton_tag": 0,
        "has_lowq2_e_tag": 0,
        "double_tagged": 0,
        "two_prong_os": 0,
        "two_prong_ee": 0,
        "two_prong_eh_or_em": 0,
        "two_prong_mumu": 0,
        "two_prong_muh_or_hh": 0,
        "ditau_kin_all_2prong": 0,
        "ditau_kin_ee": 0,
        "ditau_kin_eh": 0,
        "ditau_kin_mumu": 0,
        "ditau_kin_muh": 0,
        "ditau_kin_hh": 0,
        "ditau_kin_and_ptag": 0,
        "ditau_kin_double_tag_upsilon_recoil": 0,
        "four_prong_zero_charge": 0,
    }
    mvis_list: List[float] = []
    aco_list: List[float] = []
    recoil_masses_dt: List[float] = []

    # Crossing-angle beam four-vectors in ePIC IP6 detector frame:
    # proton (-25 mrad in x), electron head-on along -z
    P_beam = np.array([
        math.hypot(pbeam, 0.938272),
        -pbeam * math.sin(0.025),
        0.0,
        pbeam * math.cos(0.025),
    ])
    k_beam = np.array([math.hypot(ebeam, 0.000511), 0.0, 0.0, -ebeam])

    for i in range(stop):
        # Map CentralCKFTracks track index -> summed matched ECAL cluster energy
        trk_ecal: Dict[int, float] = {}
        for _cal, (ccid, cen, mt_idx, mt_cid, mc_idx, mc_cid) in calo_data.items():
            for k_rel in range(len(mt_idx[i])):
                if int(mt_cid[i][k_rel]) == central_trk_cid and int(mc_cid[i][k_rel]) == ccid:
                    t_i = int(mt_idx[i][k_rel])
                    c_i = int(mc_idx[i][k_rel])
                    if 0 <= c_i < len(cen[i]):
                        trk_ecal[t_i] = trk_ecal.get(t_i, 0.0) + float(cen[i][c_i])

        # Far-forward recoil proton (Roman Pot or Off-Momentum detector)
        p_prime = None
        for fmom, fen in ((rp_mom[i], rp_en[i]), (om_mom[i], om_en[i])):
            if p_prime is not None:
                break
            for j in range(len(fen)):
                if float(fen[j]) > 0.5 * pbeam:
                    px_p, py_p, pz_p = float(fmom.x[j]), float(fmom.y[j]), float(fmom.z[j])
                    p_prime = np.array([math.sqrt(px_p**2 + py_p**2 + pz_p**2 + 0.938272**2), px_p, py_p, pz_p])
                    break
        has_ptag = p_prime is not None
        if has_ptag:
            counts["has_proton_tag"] += 1

        # Low-Q^2 tagger scattered electron
        k_prime = None
        best_tag_p = -1.0
        for j in range(len(tag_mom.x[i])):
            tx, ty, tz = float(tag_mom.x[i][j]), float(tag_mom.y[i][j]), float(tag_mom.z[i][j])
            tp = math.sqrt(tx**2 + ty**2 + tz**2)
            if tz < 0.0 and tp > best_tag_p:
                best_tag_p = tp
                k_prime = np.array([math.hypot(tp, 0.000511), tx, ty, tz])

        # Build central reconstructed charged tracks (linked to CentralCKFTracks, pT > 0.2 GeV)
        central_tracks = []
        n_rc = len(rc_chg[i])
        for r in range(n_rc):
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
            pdg_t = abs(int(rc_pdg[i][r]))
            is_ele = 0.70 <= ep_ratio <= 1.30
            # Muon candidate: EICrecon muon/PID assignment or clean MIP-like low-ECAL track (0 < E/p < 0.25, p > 1.0 GeV)
            is_mu = (not is_ele) and (pdg_t == 13 or (0.0 < ecal_e < 0.45 and p_t > 1.2))
            kind = "e" if is_ele else ("mu" if is_mu else "h")
            central_tracks.append({
                "px": px_t,
                "py": py_t,
                "pz": pz_t,
                "p": p_t,
                "pt": pt_t,
                "q": 1 if q_t > 0 else -1,
                "ep": ep_ratio,
                "kind": kind,
            })

        # Fallback central scattered electron if >2 tracks and no low-Q^2 tagger hit:
        # separate the most backward electron (pz < -1 GeV) when 3 central tracks exist
        if k_prime is None and len(central_tracks) == 3:
            back_eles = [ idx_t for idx_t, t in enumerate(central_tracks) if t["q"] < 0 and t["kind"] == "e" and t["pz"] < -1.0 ]
            if back_eles:
                best_be = min(back_eles, key=lambda idx_t: central_tracks[idx_t]["pz"])
                bt = central_tracks.pop(best_be)
                k_prime = np.array([math.hypot(bt["p"], 0.000511), bt["px"], bt["py"], bt["pz"]])

        has_etag = k_prime is not None
        if has_etag:
            counts["has_lowq2_e_tag"] += 1

        recoil_mass = None
        if has_ptag and has_etag:
            counts["double_tagged"] += 1
            miss = k_beam + P_beam - k_prime - p_prime
            m2 = miss[0] ** 2 - miss[1] ** 2 - miss[2] ** 2 - miss[3] ** 2
            recoil_mass = math.sqrt(max(0.0, m2))
            recoil_masses_dt.append(recoil_mass)

        if len(central_tracks) == 4 and sum(t["q"] for t in central_tracks) == 0:
            counts["four_prong_zero_charge"] += 1

        if len(central_tracks) == 2 and central_tracks[0]["q"] * central_tracks[1]["q"] < 0:
            counts["two_prong_os"] += 1
            t1, t2 = central_tracks[0], central_tracks[1]
            # Assign pion/lepton mass based on identified kind
            m1 = 0.000511 if t1["kind"] == "e" else (0.105658 if t1["kind"] == "mu" else 0.13957)
            m2 = 0.000511 if t2["kind"] == "e" else (0.105658 if t2["kind"] == "mu" else 0.13957)
            e1 = math.hypot(t1["p"], m1)
            e2 = math.hypot(t2["p"], m2)
            s_e = e1 + e2
            s_px = t1["px"] + t2["px"]
            s_py = t1["py"] + t2["py"]
            s_pz = t1["pz"] + t2["pz"]
            mvis = math.sqrt(max(0.0, s_e**2 - s_px**2 - s_py**2 - s_pz**2))
            dphi = abs(math.atan2(t1["py"], t1["px"]) - math.atan2(t2["py"], t2["px"]))
            if dphi > math.pi:
                dphi = 2.0 * math.pi - dphi
            aco = 1.0 - dphi / math.pi
            mvis_list.append(mvis)
            aco_list.append(aco)

            pair_kinds = tuple(sorted((t1["kind"], t2["kind"])))
            if pair_kinds == ("e", "e"):
                counts["two_prong_ee"] += 1
            elif "e" in pair_kinds:
                counts["two_prong_eh_or_em"] += 1
            elif pair_kinds == ("mu", "mu"):
                counts["two_prong_mumu"] += 1
            else:
                counts["two_prong_muh_or_hh"] += 1

            # Ditau-like visible selection: veto elastic Upsilon dilepton peak (m_vis in [1.5, 8.5] GeV)
            # and require non-collinear neutrino-recoil acoplanarity A_phi > 0.01
            pass_ditau_kin = (1.5 <= mvis <= 8.5) and (aco > 0.01)
            if pass_ditau_kin:
                counts["ditau_kin_all_2prong"] += 1
                if pair_kinds == ("e", "e"):
                    counts["ditau_kin_ee"] += 1
                elif pair_kinds == ("e", "h"):
                    counts["ditau_kin_eh"] += 1
                elif pair_kinds == ("mu", "mu"):
                    counts["ditau_kin_mumu"] += 1
                elif pair_kinds == ("h", "mu"):
                    counts["ditau_kin_muh"] += 1
                elif pair_kinds == ("h", "h"):
                    counts["ditau_kin_hh"] += 1
                if has_ptag:
                    counts["ditau_kin_and_ptag"] += 1
                if recoil_mass is not None and 8.5 <= recoil_mass <= 11.0:
                    counts["ditau_kin_double_tag_upsilon_recoil"] += 1

    return {
        "storage_backend": storage_backend,
        "compact_xml": compact_xml,
        "mc_decayed_taus": n_mc_taus,
        "counts": counts,
        "mvis_median_GeV": round(float(sorted(mvis_list)[len(mvis_list) // 2]), 4) if mvis_list else None,
        "aco_median": round(float(sorted(aco_list)[len(aco_list) // 2]), 5) if aco_list else None,
        "double_tagged_recoil_mass_median_GeV": (
            round(float(sorted(recoil_masses_dt)[len(recoil_masses_dt) // 2]), 4) if recoil_masses_dt else None
        ),
    }


def evaluate_existing_osdf_upsilon_ee(max_events_per_sample: int = 1000) -> Dict[str, Any]:
    """Quantify ee -> ditau(ee, eh) feed-in across existing 26.12.0 OSDF Upsilon(1S,2S,3S) -> e+e- RECO files."""
    out: Dict[str, Any] = {}
    for key, info in EXISTING_UPSILON_EE_SAMPLES.items():
        url = upsilon_ee_chunk_url(key, chunk=0, protocol="https")
        setting = info["setting"]
        lumi_fb = 10.0 if setting == "9x130" else 2.5
        reco = analyze_reco_rntuple(
            source=url,
            setting=setting,
            require_rntuple_check=False,
            max_events=max_events_per_sample,
        )
        n_ev = reco["counts"]["events"]
        sigma_pb = float(info["visible_sigma_pb"])
        scale = sigma_pb * 1000.0 * lumi_fb / max(1, n_ev)
        c = reco["counts"]
        out[key] = {
            "state": info["state"],
            "setting": setting,
            "url": url,
            "visible_sigma_pb": sigma_pb,
            "lumi_fb": lumi_fb,
            "events_analyzed": n_ev,
            "counts": c,
            "mvis_median_GeV": reco["mvis_median_GeV"],
            "expected_yields_at_lumi": {
                "total_produced": round(sigma_pb * 1000.0 * lumi_fb, 2),
                "two_prong_ee_all": round(c["two_prong_ee"] * scale, 3),
                "two_prong_eh_misid_all": round(c["two_prong_eh_or_em"] * scale, 3),
                "ditau_kin_ee_feedin": round(c["ditau_kin_ee"] * scale, 3),
                "ditau_kin_eh_feedin": round(c["ditau_kin_eh"] * scale, 3),
                "ditau_kin_ptag_feedin": round(c["ditau_kin_and_ptag"] * scale, 3),
            },
        }
        print(
            f"[OSDF 26.12.0 ee feed-in] {key}: N={n_ev}, 2prong(ee={c['two_prong_ee']}, eh={c['two_prong_eh_or_em']}), "
            f"ditau_kin(ee={c['ditau_kin_ee']}, eh={c['ditau_kin_eh']})",
            flush=True,
        )
    return out


def evaluate_reference_26_12_1_ditau_signal(max_events: int = 1000) -> Dict[str, Any]:
    """Benchmark the existing 26.12.1 Upsilon(1S) -> tau+tau- (9x275-hiacc) OSDF RECO sample."""
    url = (
        f"{OSDF_HTTPS_BASE}/exclusive-Upsilon1S-hiacc-Ditau/FILE/"
        "eic_slight_Upsilon1S_9To275_ip6_hiacc_275x10_0/plain/RECO/"
        "eic_slight_Upsilon1S_9To275_ip6_hiacc_275x10_0.0012.eicrecon.edm4eic.rnt.root"
    )
    # SM LFU: B(Upsilon(1S) -> tau+tau-) = 0.0260; total coherent Upsilon(1S) 9x275 sigma = 8.829 pb -> 0.22955 pb
    sigma_pb = 8.829 * 0.0260
    lumi_fb = 2.5
    reco = analyze_reco_rntuple(source=url, setting="9x275-hiacc", require_rntuple_check=False, max_events=max_events)
    n_ev = reco["counts"]["events"]
    scale = sigma_pb * 1000.0 * lumi_fb / max(1, n_ev)
    c = reco["counts"]
    return {
        "sample": "exclusive-Upsilon1S-hiacc-Ditau (26.12.1 reference signal)",
        "setting": "9x275-hiacc",
        "url": url,
        "visible_sigma_pb": round(sigma_pb, 6),
        "lumi_fb": lumi_fb,
        "events_analyzed": n_ev,
        "mvis_median_GeV": reco["mvis_median_GeV"],
        "aco_median": reco["aco_median"],
        "double_tagged_recoil_mass_median_GeV": reco["double_tagged_recoil_mass_median_GeV"],
        "counts": c,
        "expected_yields_at_2p5fb": {
            "total_produced": round(sigma_pb * 1000.0 * lumi_fb, 2),
            "two_prong_os": round(c["two_prong_os"] * scale, 2),
            "four_prong_1x3": round(c["four_prong_zero_charge"] * scale, 2),
            "ditau_kin_all_2prong": round(c["ditau_kin_all_2prong"] * scale, 2),
            "ditau_kin_and_ptag": round(c["ditau_kin_and_ptag"] * scale, 2),
            "ditau_kin_double_tag_upsilon_recoil": round(c["ditau_kin_double_tag_upsilon_recoil"] * scale, 2),
        },
    }


def main(argv: Optional[List[str]] = None) -> int:
    raw_argv = list(sys.argv[1:] if argv is None else argv)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inside-container", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--image", default=DEFAULT_IMAGE)
    parser.add_argument("--work-root", type=Path, default=DEFAULT_WORK_ROOT)
    parser.add_argument("--output-json", type=Path, default=DEFAULT_SUMMARY_JSON)
    parser.add_argument("--skip-osdf", action="store_true", help="Skip streaming OSDF 26.12.0 ee and 26.12.1 Ditau reference")
    parser.add_argument("--osdf-events", type=int, default=1000, help="Events per OSDF reference sample")
    args = parser.parse_args(raw_argv)

    if not args.inside_container and not in_epic_container():
        forwarded = [a for a in raw_argv if a != "--inside-container"]
        return dispatch_via_docker(forwarded, args.image)

    samples_dir = args.work_root.resolve() / "samples"
    meta_files = sorted(samples_dir.glob("*/pilot_meta.json"))
    if not meta_files:
        raise FileNotFoundError(f"No pilot_meta.json files found under {samples_dir}")

    pilot_records: List[Dict[str, Any]] = []
    for mp in meta_files:
        meta = json.loads(mp.read_text(encoding="utf-8"))
        sid = meta["id"]
        setting = meta["setting"]
        ab_audit = audit_abconv_tree(
            Path(meta["abconv_tree"]),
            setting,
            expect_entries=int(meta["evgen_events"]),
        )
        record: Dict[str, Any] = {
            "id": sid,
            "category": meta["category"],
            "process": meta["process"],
            "generator": meta["generator"],
            "setting": setting,
            "abconv_preset": meta["abconv_preset"],
            "detector_compact": meta["detector_compact"],
            "cross_section_pb": meta["cross_section_pb"],
            "cross_section_err_pb": meta["cross_section_err_pb"],
            "evgen_audit": ab_audit,
            "simreco_completed": bool(meta.get("simreco_completed")),
        }
        if meta.get("simreco_completed"):
            reco_audit = analyze_reco_rntuple(
                source=meta["reco_rntuple"],
                setting=setting,
                require_rntuple_check=True,
            )
            if "epic-26.12.1" not in reco_audit["compact_xml"]:
                raise RuntimeError(f"{sid}: RECO compactFile does not reference epic-26.12.1: {reco_audit['compact_xml']}")
            lumi_fb = 10.0 if setting == "9x130" else 2.5
            n_sr = reco_audit["counts"]["events"]
            scale = float(meta["cross_section_pb"]) * 1000.0 * lumi_fb / max(1, n_sr)
            c = reco_audit["counts"]
            reco_audit["lumi_fb"] = lumi_fb
            reco_audit["expected_yields_at_lumi"] = {
                "total_produced": round(float(meta["cross_section_pb"]) * 1000.0 * lumi_fb, 2),
                "two_prong_os": round(c["two_prong_os"] * scale, 3),
                "ditau_kin_all_2prong": round(c["ditau_kin_all_2prong"] * scale, 3),
                "ditau_kin_mumu": round(c["ditau_kin_mumu"] * scale, 3),
                "ditau_kin_muh": round(c["ditau_kin_muh"] * scale, 3),
                "ditau_kin_ee": round(c["ditau_kin_ee"] * scale, 3),
                "ditau_kin_eh": round(c["ditau_kin_eh"] * scale, 3),
                "ditau_kin_hh": round(c["ditau_kin_hh"] * scale, 3),
                "ditau_kin_and_ptag": round(c["ditau_kin_and_ptag"] * scale, 3),
                "ditau_kin_double_tag_upsilon_recoil": round(c["ditau_kin_double_tag_upsilon_recoil"] * scale, 3),
                "four_prong_zero_charge": round(c["four_prong_zero_charge"] * scale, 3),
            }
            record["reco_26_12_1_audit"] = reco_audit
        pilot_records.append(record)
        print(
            f"[VALIDATED] {sid}: sigma={meta['cross_section_pb']:.5g} pb, "
            f"Q2_max={ab_audit['q2_max_GeV2']}, W=[{ab_audit['w_min_GeV']},{ab_audit['w_max_GeV']}] GeV, "
            f"xangle={ab_audit['proton_xangle_mrad']} mrad"
            + (
                f", RECO(26.12.1 rntuple N={record['reco_26_12_1_audit']['counts']['events']}, "
                f"2prong={record['reco_26_12_1_audit']['counts']['two_prong_os']}, "
                f"ditau_kin={record['reco_26_12_1_audit']['counts']['ditau_kin_all_2prong']})"
                if record["simreco_completed"]
                else ""
            ),
            flush=True,
        )

    summary: Dict[str, Any] = {
        "software_release": "26.12.1-stable",
        "detector_geometry": "epic_craterlake (epic-26.12.1)",
        "output_backend": "ROOT::RNTuple (.eicrecon.edm4eic.rnt.root)",
        "pilots_26_12_1": pilot_records,
    }
    if not args.skip_osdf:
        summary["reference_signal_26_12_1_ditau"] = evaluate_reference_26_12_1_ditau_signal(max_events=args.osdf_events)
        summary["existing_26_12_0_upsilon_ee_feedin"] = evaluate_existing_osdf_upsilon_ee(
            max_events_per_sample=args.osdf_events
        )

    out_path = args.output_json.resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote complete validation summary -> {out_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
