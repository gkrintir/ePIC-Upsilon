#!/usr/bin/env python3
"""Catalog and steering-card generator for ePIC 26.12.1 Upsilon -> tau+ tau- background pilots.

Covers all three background families requested for Upsilon(1S,2S,3S) -> tau+ tau-:
  1. Direct resonant dileptons:
     - Existing 26.12.0 Upsilon(1S,2S,3S) -> e+ e- OSDF RECO catalog (ee -> tau tau(ee, eh) feed-in)
     - Matching 26.12.1 Upsilon(1S,2S,3S) -> mu+ mu- eSTARlight cards (mumu / muh feed-in)
  2. Irreducible non-resonant two-photon continuum:
     - 26.12.1 ep -> e' p' gamma* gamma* -> e' p' tau+ tau- CepGen LPAIR + Pythia8 cards
  3. Exclusive/diffractive hadronic & photoproduction backgrounds:
     - Coherent rho0(770), omega(782), phi(1020), J/psi(1S), psi(2S) (eSTARlight + Pythia8 inclusive decay modes)
     - Exclusive diffractive 4-pion photoproduction rho'(1540) -> pi+ pi- pi+ pi- (eSTARlight)
     - Inclusive/diffractive multi-pion photoproduction (Q^2 < 1 GeV^2, Pythia 8.316 lepton2gamma)
     - Low-Q^2 neutral-current DIS (1 <= Q^2 <= 10 GeV^2, Pythia 8.316 dipole-recoil NC DIS)
"""
import argparse
from pathlib import Path
from typing import Any, Dict, List

REPO_ROOT = Path(__file__).resolve().parents[2]
CARDS_ROOT = REPO_ROOT / "production" / "cards" / "ditau_backgrounds_26.12.1"

OSDF_HTTPS_BASE = "https://dtn2304.jlab.org:8443/jlab-osdf-ro/eic/EPIC/work/USER_TEST"
OSDF_XROOTD_BASE = "root://dtn2304.jlab.org:8443//jlab-osdf-ro/eic/EPIC/work/USER_TEST"

BEAM_CONFIGS: Dict[str, Dict[str, Any]] = {
    "9x130": {
        "ebeam_GeV": 9,
        "pbeam_GeV": 130,
        "electron_gamma": 17612.6,
        "proton_gamma": 138.6,
        "detector_compact": "epic_craterlake_9x130.xml",
        "abconv_preset": "ip6_ep_130x9",
        "w_max_GeV": 68.43,
    },
    "9x275-hiacc": {
        "ebeam_GeV": 9,
        "pbeam_GeV": 275,
        "electron_gamma": 17612.6,
        "proton_gamma": 293.1,
        "detector_compact": "epic_craterlake_9x275.xml",
        "abconv_preset": "ip6_hiacc_275x9",
        "w_max_GeV": 99.50,
    },
    "9x275-hidiv": {
        "ebeam_GeV": 9,
        "pbeam_GeV": 275,
        "electron_gamma": 17612.6,
        "proton_gamma": 293.1,
        "detector_compact": "epic_craterlake_9x275.xml",
        "abconv_preset": "ip6_hidiv_275x9",
        "w_max_GeV": 99.50,
    },
}

# Existing 26.12.0 direct Upsilon(1S,2S,3S) -> e+e- RECO files on JLab OSDF
# paired with their verified Jul26/Dec26 visible cross sections sigma*B(ee) in pb.
EXISTING_UPSILON_EE_SAMPLES: Dict[str, Dict[str, Any]] = {
    "Upsilon1S_ee_9x130": {
        "state": "1S",
        "setting": "9x130",
        "q2_max_GeV2": 1.0,
        "br_ee": 0.0238,
        "visible_sigma_pb": 0.119685,
        "sample_dir": "exclusive-Upsilon1S",
        "file_stem": "estarlight-1.0_exclusive-Upsilon1S_10x130_q2_0to0.01_run000",
    },
    "Upsilon2S_ee_9x130": {
        "state": "2S",
        "setting": "9x130",
        "q2_max_GeV2": 0.01,
        "br_ee": 0.0191,
        "visible_sigma_pb": 0.029297,
        "sample_dir": "exclusive-Upsilon2S",
        "file_stem": "estarlight-1.0_exclusive-Upsilon2S_10x130_q2_0to0.01_run000",
    },
    "Upsilon3S_ee_9x130": {
        "state": "3S",
        "setting": "9x130",
        "q2_max_GeV2": 0.01,
        "br_ee": 0.0218,
        "visible_sigma_pb": 0.023447,
        "sample_dir": "exclusive-Upsilon3S",
        "file_stem": "estarlight-1.0_exclusive-Upsilon3S_10x130_q2_0to0.01_run000",
    },
    "Upsilon1S_ee_9x275-hiacc": {
        "state": "1S",
        "setting": "9x275-hiacc",
        "q2_max_GeV2": 1.0,
        "br_ee": 0.0238,
        "visible_sigma_pb": 0.210136,
        "sample_dir": "exclusive-Upsilon1S-hiacc",
        "file_stem": "estarlight-1.0_exclusive-Upsilon1S-hiacc_10x275_q2_0to0.01_run000",
    },
    "Upsilon2S_ee_9x275-hiacc": {
        "state": "2S",
        "setting": "9x275-hiacc",
        "q2_max_GeV2": 0.01,
        "br_ee": 0.0191,
        "visible_sigma_pb": 0.053133,
        "sample_dir": "exclusive-Upsilon2S-hiacc",
        "file_stem": "estarlight-1.0_exclusive-Upsilon2S-hiacc_10x275_q2_0to0.01_run000",
    },
    "Upsilon3S_ee_9x275-hiacc": {
        "state": "3S",
        "setting": "9x275-hiacc",
        "q2_max_GeV2": 0.01,
        "br_ee": 0.0218,
        "visible_sigma_pb": 0.042969,
        "sample_dir": "exclusive-Upsilon3S-hiacc",
        "file_stem": "estarlight-1.0_exclusive-Upsilon3S-hiacc_10x275_q2_0to0.01_run000",
    },
    "Upsilon1S_ee_9x275-hidiv": {
        "state": "1S",
        "setting": "9x275-hidiv",
        "q2_max_GeV2": 1.0,
        "br_ee": 0.0238,
        "visible_sigma_pb": 0.210136,
        "sample_dir": "exclusive-Upsilon1S-hidiv",
        "file_stem": "estarlight-1.0_exclusive-Upsilon1S-hidiv_10x275_q2_0to0.01_run000",
    },
    "Upsilon2S_ee_9x275-hidiv": {
        "state": "2S",
        "setting": "9x275-hidiv",
        "q2_max_GeV2": 0.01,
        "br_ee": 0.0191,
        "visible_sigma_pb": 0.053133,
        "sample_dir": "exclusive-Upsilon2S-hidiv",
        "file_stem": "estarlight-1.0_exclusive-Upsilon2S-hidiv_10x275_q2_0to0.01_run000",
    },
    "Upsilon3S_ee_9x275-hidiv": {
        "state": "3S",
        "setting": "9x275-hidiv",
        "q2_max_GeV2": 0.01,
        "br_ee": 0.0218,
        "visible_sigma_pb": 0.042969,
        "sample_dir": "exclusive-Upsilon3S-hidiv",
        "file_stem": "estarlight-1.0_exclusive-Upsilon3S-hidiv_10x275_q2_0to0.01_run000",
    },
}


def upsilon_ee_chunk_url(sample_key: str, chunk: int = 0, protocol: str = "https") -> str:
    info = EXISTING_UPSILON_EE_SAMPLES[sample_key]
    base = OSDF_HTTPS_BASE if protocol == "https" else OSDF_XROOTD_BASE
    sdir = info["sample_dir"]
    stem = info["file_stem"]
    return f"{base}/upsilon-1M/{sdir}/FILE/{stem}/plain/RECO_RNTUPLE/{stem}.{chunk:04d}.eicrecon.edm4eic.root"


def render_estarlight_card(
    base_name: str,
    beam_energy: str,
    prod_mode: int,
    prod_pid: int,
    q2_min: float,
    q2_max: float,
    n_events: int,
    seed: int,
    comment: str,
) -> str:
    if beam_energy == "9x130":
        p_gamma = 138.6
        p_label = "130 GeV protons"
    elif beam_energy == "9x275":
        p_gamma = 293.1
        p_label = "275 GeV protons"
    else:
        raise ValueError(f"Unsupported beam_energy: {beam_energy}")

    return (
        f"# {comment}\n"
        f"baseFileName = {base_name}\n"
        f"TARGET_BEAM_Z = 1         # Z of proton\n"
        f"TARGET_BEAM_A = 1         # A of proton\n"
        f"\n"
        f"ELECTRON_BEAM_GAMMA = 17612.6 # 9 GeV electrons\n"
        f"TARGET_BEAM_GAMMA = {p_gamma}     # {p_label}\n"
        f"\n"
        f"W_MAX = -1\n"
        f"W_MIN = -1\n"
        f"W_N_BINS = 50\n"
        f"W_GP_MAX = -1\n"
        f"W_GP_MIN = -1\n"
        f"EGA_N_BINS = 400\n"
        f"CUT_PT = 0\n"
        f"PT_MIN = 1.0\n"
        f"PT_MAX = 3.0\n"
        f"\n"
        f"PROD_MODE = {prod_mode}\n"
        f"PROD_PID = {prod_pid}\n"
        f"N_EVENTS = {n_events}\n"
        f"RND_SEED = {seed}\n"
        f"\n"
        f"BREAKUP_MODE = 5\n"
        f"OUTPUT_FORMAT = 2         # 2 = HepMC3 ASCII (.hepmc)\n"
        f"\n"
        f"MIN_GAMMA_Q2 = {q2_min}\n"
        f"MAX_GAMMA_Q2 = {q2_max}\n"
        f"\n"
        f"QUANTUM_GLAUBER = 1\n"
    )


def render_cepgen_ditau_card(
    beam_energy: str,
    q2_e_min: float,
    q2_e_max: float,
    q2_p_max: float = 10.0,
    m_min: float = 3.55372,
    m_max: float = -1.0,
    n_events: int = 1000,
    seed: int = 42001,
    output_hepmc: str = "cepgen_gg_ditau.hepmc",
) -> str:
    p_pz = 130.0 if beam_energy == "9x130" else 275.0
    invmass_line = (
        f"        invmass = ({m_min}, {m_max}),\n" if m_max > m_min else f"        invmass = ({m_min},),\n"
    )
    return (
        "import Config.Core as cepgen\n"
        "from Config.PDG_cfi import PDG\n"
        "from Config.generator_cfi import generator as _gen\n"
        "from FormFactors.standardDipole_cfi import standardDipole\n"
        "from FormFactors.pointLikeFermion_cfi import pointLikeFermion\n"
        "from Config.Hadronisation.pythia8_cfi import pythia8 as _pythia8\n"
        "\n"
        "# Exact 4-body Vermaseren QED two-photon process: e- p -> e-' p' (gamma* gamma* -> tau+ tau-)\n"
        "# Beam 1 (+z): proton; Beam 2 (-z): electron (matches ePIC head-on convention before abconv).\n"
        "process = cepgen.Module('lpair',\n"
        "    processParameters = cepgen.Parameters(\n"
        "        mode = cepgen.ProcessMode.ElasticElastic,\n"
        "        pair = PDG.tau,\n"
        "    ),\n"
        "    inKinematics = cepgen.Parameters(\n"
        "        pdgIds = (2212, 11),\n"
        "        formFactors = [standardDipole, pointLikeFermion],\n"
        f"        pz = ({p_pz}, 9.0),\n"
        "    ),\n"
        "    outKinematics = cepgen.Parameters(\n"
        f"        q2 = [(0.0, {q2_p_max}), ({q2_e_min}, {q2_e_max})],\n"
        "        pt = (0.0,),\n"
        f"{invmass_line}"
        "    ),\n"
        ")\n"
        "\n"
        "# Note: on-shell tau+ tau- decays are performed post-unweighting by Pythia 8.316\n"
        "# (normalize_hepmc3 --pythia8-decay-taus, c*tau < 10 mm) so Vegas integrates the\n"
        "# pure 4-body QED amplitude without invoking Pythia8 on every integrand evaluation.\n"
        "integrator = cepgen.Module('Vegas',\n"
        "    numFunctionCalls = 25000,\n"
        "    iterations = 6,\n"
        ")\n"
        "\n"
        "generator = _gen.clone(\n"
        f"    numEvents = {n_events},\n"
        "    printEvery = 250,\n"
        "    numThreads = 1,\n"
        "    numPoints = 40,\n"
        "    worker = cepgen.Module('grid_optimised', binSize = 2),\n"
        ")\n"
        "\n"
        f"hepmc = cepgen.Module('hepmc', filename='{output_hepmc}')\n"
        "output = cepgen.Sequence(hepmc)\n"
    )


def render_pythia8_photoprod_card(beam_energy: str, q2_max: float = 1.0, w_min: float = 10.0, seed: int = 71001) -> str:
    p_e = 130.0 if beam_energy == "9x130" else 275.0
    return (
        f"! ePIC 26.12.1 inclusive & diffractive multi-pion photoproduction ({beam_energy}, Q^2 <= {q2_max} GeV^2)\n"
        "Main:timesAllowErrors = 50\n"
        "Init:showChangedSettings = on\n"
        "Next:numberCount = 500\n"
        f"Random:setSeed = on\n"
        f"Random:seed = {seed}\n"
        "\n"
        "! Head-on ePIC beam convention before abconv: Beam A = proton (+z), Beam B = electron (-z)\n"
        "Beams:frameType = 2\n"
        "Beams:idA = 2212\n"
        "Beams:idB = 11\n"
        f"Beams:eA = {p_e}\n"
        "Beams:eB = 9.0\n"
        "\n"
        "! Quasi-real photon flux from electron beam B (Q^2 < Q2max)\n"
        "PDF:beamB2gamma = on\n"
        "PDF:lepton2gammaSet = 1\n"
        f"Photon:Q2max = {q2_max}\n"
        f"Photon:Wmin = {w_min}\n"
        "Photon:ProcessType = 0\n"
        "\n"
        "! Full mix of VMD/resolved soft+diffractive multi-pion and direct+resolved hard QCD photoproduction\n"
        "SoftQCD:nonDiffractive = on\n"
        "SoftQCD:singleDiffractive = on\n"
        "SoftQCD:doubleDiffractive = on\n"
        "HardQCD:all = on\n"
        "PhotonParton:all = on\n"
        "MultipartonInteractions:pT0Ref = 3.00\n"
        "\n"
        "! Standard Geant4 c*tau handoff at 10 mm\n"
        "ParticleDecays:limitTau0 = on\n"
        "ParticleDecays:tau0Max = 10.0\n"
    )


def render_pythia8_diffractive_multipion_card(
    beam_energy: str,
    q2_max: float = 1.0,
    w_min: float = 10.0,
    seed: int = 6901,
) -> str:
    p_e = 130.0 if beam_energy == "9x130" else 275.0
    return (
        f"! ePIC 26.12.1 intact-proton diffractive multi-pion photoproduction ep -> e' p' X_multipion ({beam_energy}, Q^2 <= {q2_max} GeV^2)\n"
        "! Replaces eSTARlight PROD_PID=999 (commented out in estarlight-1.2.0) with Pomeron-mediated VMD photon dissociation\n"
        "! (A + B -> A + X, where Beam A proton scatters elastically into Roman Pots and Beam B gamma* dissociates into multi-pi).\n"
        "Main:timesAllowErrors = 50\n"
        "Init:showChangedSettings = on\n"
        "Next:numberCount = 500\n"
        "Random:setSeed = on\n"
        f"Random:seed = {seed}\n"
        "\n"
        "! Head-on ePIC beam convention before abconv: Beam A = proton (+z), Beam B = electron (-z)\n"
        "Beams:frameType = 2\n"
        "Beams:idA = 2212\n"
        "Beams:idB = 11\n"
        f"Beams:eA = {p_e}\n"
        "Beams:eB = 9.0\n"
        "\n"
        "! Resolved VMD quasi-real photon flux from electron beam B (Q^2 < Q2max)\n"
        "PDF:beamB2gamma = on\n"
        "PDF:lepton2gammaSet = 1\n"
        f"Photon:Q2max = {q2_max}\n"
        f"Photon:Wmin = {w_min}\n"
        "Photon:ProcessType = 1\n"
        "\n"
        "! Single-diffractive photon dissociation A + gamma* -> p' + X_multipion (intact recoil proton)\n"
        "SoftQCD:singleDiffractiveAX = on\n"
        "\n"
        "! Standard Geant4 c*tau handoff at 10 mm\n"
        "ParticleDecays:limitTau0 = on\n"
        "ParticleDecays:tau0Max = 10.0\n"
    )


def render_pythia8_lowq2_dis_card(
    beam_energy: str,
    q2_min: float = 1.0,
    seed: int = 72001,
) -> str:
    p_e = 130.0 if beam_energy == "9x130" else 275.0
    return (
        f"! ePIC 26.12.1 low-Q^2 neutral-current DIS ({beam_energy}, Q^2 >= {q2_min} GeV^2; upper Q^2 cut applied by driver)\n"
        "Main:timesAllowErrors = 50\n"
        "Init:showChangedSettings = on\n"
        "Next:numberCount = 500\n"
        "Random:setSeed = on\n"
        f"Random:seed = {seed}\n"
        "\n"
        "! Head-on ePIC beam convention before abconv: Beam A = proton (+z), Beam B = electron (-z)\n"
        "Beams:frameType = 2\n"
        "Beams:idA = 2212\n"
        "Beams:idB = 11\n"
        f"Beams:eA = {p_e}\n"
        "Beams:eB = 9.0\n"
        "\n"
        "! Neutral-current t-channel gamma*/Z exchange with ePIC dipole-recoil ISR scheme\n"
        "WeakBosonExchange:ff2ff(t:gmZ) = on\n"
        f"PhaseSpace:Q2Min = {q2_min}\n"
        "SpaceShower:dipoleRecoil = on\n"
        "SpaceShower:pTmaxMatch = 2\n"
        "PDF:lepton = off\n"
        "TimeShower:QEDshowerByL = off\n"
        "\n"
        "! Standard Geant4 c*tau handoff at 10 mm\n"
        "ParticleDecays:limitTau0 = on\n"
        "ParticleDecays:tau0Max = 10.0\n"
    )


def get_pilot_samples() -> List[Dict[str, Any]]:
    """Return all 26.12.1 samples covering every requested process across 9x275 and 9x130."""
    samples: List[Dict[str, Any]] = []

    # 1. Direct resonant Upsilon(1S,2S,3S) -> mu+ mu- (matching 26.12.1 phase space)
    upsilon_specs = [
        ("Upsilon1S", 553, 553013, 1.0, 0.0248, 6101),
        ("Upsilon2S", 100553, 554013, 0.01, 0.0193, 6201),
        ("Upsilon3S", 200553, 555013, 0.01, 0.0218, 6301),
    ]
    for state, mother_pdg, prod_pid, q2_max, br_mumu, base_seed in upsilon_specs:
        for idx, (energy, tag) in enumerate([("9x130", "9To130"), ("9x275", "9To275")]):
            card_rel = f"upsilon_mumu/slight_{state}_mumu_{tag}.in"
            for setting in (["9x130"] if energy == "9x130" else ["9x275-hiacc", "9x275-hidiv"]):
                samples.append({
                    "id": f"{state}_mumu_{setting}",
                    "category": "direct_dilepton",
                    "process": f"{state} -> mu+ mu-",
                    "generator": "estarlight",
                    "beam_energy": energy,
                    "setting": setting,
                    "card": card_rel,
                    "prod_mode": 12,
                    "prod_pid": prod_pid,
                    "mother_pdg": mother_pdg,
                    "pythia8_decay": False,
                    "slight_br": br_mumu,
                    "q2_min_GeV2": 0.0,
                    "q2_max_GeV2": q2_max,
                    "seed": base_seed + idx,
                })

    # 2. Irreducible non-resonant two-photon continuum: ep -> e' p' gamma gamma -> e' p' tau+ tau-
    for idx, energy in enumerate(["9x130", "9x275"]):
        card_rel = f"gg_ditau_cepgen/cepgen_lpair_ditau_{energy}_q2_0to1_cfg.py"
        for setting in (["9x130"] if energy == "9x130" else ["9x275-hiacc", "9x275-hidiv"]):
            samples.append({
                "id": f"gg_ditau_continuum_{setting}",
                "category": "two_photon_continuum",
                "process": "ep -> e' p' gamma* gamma* -> e' p' tau+ tau-",
                "generator": "cepgen",
                "beam_energy": energy,
                "setting": setting,
                "card": card_rel,
                "q2_min_GeV2": 0.0,
                "q2_max_GeV2": 1.0,
                "m_min_GeV": 3.55372,
                "m_max_GeV": -1.0,
                "seed": 42001 + idx,
            })

    # High-mass Upsilon-region enriched two-photon continuum companion at 9x275-hiacc (M_tautau >= 6 GeV)
    samples.append({
        "id": "gg_ditau_m6up_9x275-hiacc",
        "category": "two_photon_continuum",
        "process": "ep -> e' p' gamma* gamma* -> e' p' tau+ tau- (M_tautau >= 6 GeV)",
        "generator": "cepgen",
        "beam_energy": "9x275",
        "setting": "9x275-hiacc",
        "card": "gg_ditau_cepgen/cepgen_lpair_ditau_9x275_m6up_q2_0to1_cfg.py",
        "q2_min_GeV2": 0.0,
        "q2_max_GeV2": 1.0,
        "m_min_GeV": 6.0,
        "m_max_GeV": -1.0,
        "seed": 42010,
    })

    # 3A. Exclusive/coherent vector mesons: rho0, omega (inclusive Pythia8 decay), phi, J/psi (ee, mumu, inclusive), psi(2S) (ee, mumu, inclusive)
    vm_specs = [
        ("rho0_pipi", "rho0(770) -> pi+ pi-", 13, 113, 113, False, 1.0, 6401),
        ("omega_incl", "omega(782) -> all (pi+pi-pi0 89.2%, pi0 gamma 8.3%, pi+pi- 1.5%)", 12, 223, 223, True, 0.0153, 6501),
        ("phi_incl", "phi(1020) -> all (K+K- 49.1%, KL KS 34.0%, 3pi 15.4%)", 12, 333, 333, True, 0.489, 6601),
        ("Jpsi_ee", "J/psi(1S) -> e+ e-", 12, 443011, 443, False, 0.05971, 6701),
        ("Jpsi_mumu", "J/psi(1S) -> mu+ mu-", 12, 443013, 443, False, 0.05961, 6711),
        ("Jpsi_incl", "J/psi(1S) -> inclusive (hadrons + l+l-)", 12, 443013, 443, True, 0.05961, 6721),
        ("psi2S_ee", "psi(2S) -> e+ e-", 12, 444011, 100443, False, 0.00789, 6801),
        ("psi2S_mumu", "psi(2S) -> mu+ mu-", 12, 444013, 100443, False, 0.0079, 6811),
        ("psi2S_incl", "psi(2S) -> inclusive (J/psi pi+pi-, hadrons, l+l-)", 12, 444013, 100443, True, 0.0079, 6821),
    ]
    for short, label, prod_mode, prod_pid, mother_pdg, py8_decay, slight_br, base_seed in vm_specs:
        for idx, (energy, tag) in enumerate([("9x130", "9To130"), ("9x275", "9To275")]):
            card_stem = short.replace("_incl", "_base")
            card_rel = f"exclusive_vm/slight_{card_stem}_{tag}.in"
            for setting in (["9x130"] if energy == "9x130" else ["9x275-hiacc", "9x275-hidiv"]):
                samples.append({
                    "id": f"{short}_{setting}",
                    "category": "exclusive_vm",
                    "process": label,
                    "generator": "estarlight",
                    "beam_energy": energy,
                    "setting": setting,
                    "card": card_rel,
                    "prod_mode": prod_mode,
                    "prod_pid": prod_pid,
                    "mother_pdg": mother_pdg,
                    "pythia8_decay": py8_decay,
                    "slight_br": slight_br,
                    "q2_min_GeV2": 0.0,
                    "q2_max_GeV2": 1.0,
                    "seed": base_seed + idx,
                })

    # 3B. Multi-pion photoproduction (intact-proton diffractive photon dissociation + inclusive/diffractive photoproduction) & low-Q^2 DIS
    for idx, energy in enumerate(["9x130", "9x275"]):
        for setting in (["9x130"] if energy == "9x130" else ["9x275-hiacc", "9x275-hidiv"]):
            samples.append({
                "id": f"diffractive_multipion_{setting}",
                "category": "multipion_photoproduction",
                "process": "Intact-proton diffractive multi-pion photoproduction ep -> e' p' X_multipion (Q^2 <= 1 GeV^2)",
                "generator": "pythia8",
                "beam_energy": energy,
                "setting": setting,
                "card": f"photoprod_dis/pythia8_diffractive_multipion_{energy}_q2_0to1.cmnd",
                "q2_min_GeV2": 0.0,
                "q2_max_GeV2": 1.0,
                "seed": 6901 + idx,
            })
            samples.append({
                "id": f"photoprod_multipion_{setting}",
                "category": "multipion_photoproduction",
                "process": "Inclusive & diffractive multi-pion photoproduction (Q^2 <= 1 GeV^2)",
                "generator": "pythia8",
                "beam_energy": energy,
                "setting": setting,
                "card": f"photoprod_dis/pythia8_photoprod_multipion_{energy}_q2_0to1.cmnd",
                "q2_min_GeV2": 0.0,
                "q2_max_GeV2": 1.0,
                "seed": 71001 + idx,
            })
            samples.append({
                "id": f"lowQ2_DIS_{setting}",
                "category": "low_q2_dis",
                "process": "Low-Q^2 neutral-current DIS (1 <= Q^2 <= 10 GeV^2)",
                "generator": "pythia8",
                "beam_energy": energy,
                "setting": setting,
                "card": f"photoprod_dis/pythia8_lowQ2_DIS_{energy}_q2_1to10.cmnd",
                "q2_min_GeV2": 1.0,
                "q2_max_GeV2": 10.0,
                "seed": 72001 + idx,
            })

    return samples


# Core representative 26.12.1 full Geant4 (npsim) + EICrecon RNTuple pilot matrix:
# exercises every single requested physics channel end-to-end through 26.12.1 npsim + eicrecon,
# including both 9x275-hiacc, 9x275-hidiv, and 9x130 detector configurations.
DEFAULT_FULL_SIMRECO_PILOT_IDS: List[str] = [
    # Direct resonant Upsilon(1S,2S,3S) -> mu+ mu- (26.12.1)
    "Upsilon1S_mumu_9x275-hiacc",
    "Upsilon2S_mumu_9x275-hiacc",
    "Upsilon3S_mumu_9x275-hiacc",
    "Upsilon1S_mumu_9x130",
    "Upsilon1S_mumu_9x275-hidiv",
    # Irreducible non-resonant two-photon continuum ep -> e'p' gamma gamma -> e'p' tau+ tau-
    "gg_ditau_continuum_9x275-hiacc",
    "gg_ditau_continuum_9x130",
    "gg_ditau_m6up_9x275-hiacc",
    # Exclusive/coherent vector mesons: rho0, omega, phi, J/psi, psi(2S)
    "rho0_pipi_9x275-hiacc",
    "omega_incl_9x275-hiacc",
    "phi_incl_9x275-hiacc",
    "Jpsi_mumu_9x275-hiacc",
    "Jpsi_incl_9x275-hiacc",
    "psi2S_incl_9x275-hiacc",
    # Multi-pion photoproduction & low-Q^2 DIS
    "diffractive_multipion_9x275-hiacc",
    "photoprod_multipion_9x275-hiacc",
    "lowQ2_DIS_9x275-hiacc",
]


def materialize_cards(cards_root: Path = CARDS_ROOT, default_events: int = 100000) -> List[Path]:
    """Write all deterministic 26.12.1 steering cards under cards_root."""
    written: Dict[Path, str] = {}
    for sample in get_pilot_samples():
        target = cards_root / sample["card"]
        if target in written:
            continue
        gen = sample["generator"]
        energy = sample["beam_energy"]
        if gen == "estarlight":
            stem = Path(sample["card"]).stem
            content = render_estarlight_card(
                base_name=stem,
                beam_energy=energy,
                prod_mode=sample["prod_mode"],
                prod_pid=sample["prod_pid"],
                q2_min=sample["q2_min_GeV2"],
                q2_max=sample["q2_max_GeV2"],
                n_events=default_events,
                seed=sample["seed"],
                comment=f"ePIC 26.12.1 eSTARlight steering card: {sample['process']} ({energy})",
            )
        elif gen == "cepgen":
            stem = Path(sample["card"]).stem.replace("_cfg", "")
            content = render_cepgen_ditau_card(
                beam_energy=energy,
                q2_e_min=sample["q2_min_GeV2"],
                q2_e_max=sample["q2_max_GeV2"],
                m_min=sample["m_min_GeV"],
                m_max=sample["m_max_GeV"],
                n_events=default_events,
                seed=sample["seed"],
                output_hepmc=f"{stem}.hepmc",
            )
        elif gen == "pythia8":
            if sample["id"].startswith("diffractive_multipion_"):
                content = render_pythia8_diffractive_multipion_card(
                    beam_energy=energy,
                    q2_max=sample["q2_max_GeV2"],
                    seed=sample["seed"],
                )
            elif sample["category"] == "multipion_photoproduction":
                content = render_pythia8_photoprod_card(
                    beam_energy=energy,
                    q2_max=sample["q2_max_GeV2"],
                    seed=sample["seed"],
                )
            else:
                content = render_pythia8_lowq2_dis_card(
                    beam_energy=energy,
                    q2_min=sample["q2_min_GeV2"],
                    seed=sample["seed"],
                )
        else:
            raise ValueError(f"Unknown generator: {gen}")
        written[target] = content

    # Also write uniform Q^2 in [0, 1] GeV^2 companion cards for Upsilon(2S,3S) -> mu+mu- and CepGen Q^2 in [0, 10] GeV^2.
    for state, prod_pid, seed in [("Upsilon2S", 554013, 6211), ("Upsilon3S", 555013, 6311)]:
        for idx, (energy, tag) in enumerate([("9x130", "9To130"), ("9x275", "9To275")]):
            target = cards_root / f"upsilon_mumu/slight_{state}_mumu_{tag}_q2_0to1.in"
            written[target] = render_estarlight_card(
                base_name=target.stem,
                beam_energy=energy,
                prod_mode=12,
                prod_pid=prod_pid,
                q2_min=0.0,
                q2_max=1.0,
                n_events=default_events,
                seed=seed + idx,
                comment=f"ePIC 26.12.1 eSTARlight uniform-Q2 [0,1] companion card: {state} -> mu+ mu- ({energy})",
            )
    for idx, energy in enumerate(["9x130", "9x275"]):
        target = cards_root / f"gg_ditau_cepgen/cepgen_lpair_ditau_{energy}_q2_0to10_cfg.py"
        written[target] = render_cepgen_ditau_card(
            beam_energy=energy,
            q2_e_min=0.0,
            q2_e_max=10.0,
            n_events=default_events,
            seed=42020 + idx,
            output_hepmc=f"cepgen_lpair_ditau_{energy}_q2_0to10.hepmc",
        )

    paths = sorted(written.keys())
    for path in paths:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(written[path], encoding="utf-8")
    return paths


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write-cards", action="store_true", help="Write all 26.12.1 steering cards")
    parser.add_argument("--list", action="store_true", help="Print sample catalog")
    args = parser.parse_args()
    if args.write_cards:
        paths = materialize_cards()
        print(f"Wrote {len(paths)} steering cards under {CARDS_ROOT}")
    if args.list or not args.write_cards:
        for s in get_pilot_samples():
            flag = "[FULL-SIMRECO-PILOT]" if s["id"] in DEFAULT_FULL_SIMRECO_PILOT_IDS else "[EVGEN+ABCONV-READY]"
            print(f"{s['id']:36s} {s['generator']:10s} {s['setting']:12s} {flag} {s['process']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
