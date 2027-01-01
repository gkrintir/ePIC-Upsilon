# `26.12.1` Pilot Campaign: $\Upsilon(1\text{S}, 2\text{S}, 3\text{S}) \to \tau^{+}\tau^{-}$ Feed-In and Background Samples

This note documents the steering cards, `ePIC 26.12.1` (`npsim` + `eicrecon` `ROOT::RNTuple`) pilot production pipeline, validation benchmarks, and per-sample validation plots across all three background and feed-in families required for exclusive $\Upsilon(1\text{S}, 2\text{S}, 3\text{S}) \to \tau^{+}\tau^{-}$ at `9×130 GeV` and `9×275 GeV` (`hiacc` and `hidiv` IP6 optics).

- **Steering cards (`39` deterministic cards)**: [`production/cards/ditau_backgrounds_26.12.1/`](../production/cards/ditau_backgrounds_26.12.1/README.md)
- **Catalog & card generator**: [`production/ditau_pilots/catalog.py`](../production/ditau_pilots/catalog.py)
- **`orderA` `HepMC3` normalizer & `Pythia 8.316` decayer**: [`production/ditau_pilots/src/normalize_hepmc3.cc`](../production/ditau_pilots/src/normalize_hepmc3.cc), [`production/ditau_pilots/src/run_pythia8_hepmc3.cc`](../production/ditau_pilots/src/run_pythia8_hepmc3.cc)
- **End-to-end `26.12.1` pilot runner**: [`production/ditau_pilots/run_pilot.py`](../production/ditau_pilots/run_pilot.py)
- **Truth, `26.12.1` RNTuple & OSDF feed-in validator**: [`production/ditau_pilots/validate_pilots.py`](../production/ditau_pilots/validate_pilots.py)
- **Per-sample & cross-sample validation plotter**: [`production/ditau_pilots/plot_pilots.py`](../production/ditau_pilots/plot_pilots.py)
- **Committed validation summary JSON (`49` EVGEN+`abconv` + `17` `26.12.1` Sim/Reco + `10` OSDF benchmarks)**: [`analysis/data/ditau_pilots/pilot_validation_summary.json`](../analysis/data/ditau_pilots/pilot_validation_summary.json)

![Cross sections and reconstructed yield progression across all 26.12.1 Upsilon -> ditau signal, dilepton feed-in, and background processes](plots/ditau_pilots/overview_cross_sections_and_cutflow.png)

---

## 1. Software Stack, Phase-Space Parity, and `orderA` Conventions

All `26.12.1` pilot samples match the public `USER_TEST/exclusive-Upsilon1S-hiacc-Ditau` (`26.12.1`) campaign conventions:

1. **Container & Detector Release**: `eicweb/eic_xl:26.12.1-stable` (`/opt/detector/epic-26.12.1/bin/thisepic.sh`), `epic_craterlake_9x130.xml` (`9×130 GeV`) and `epic_craterlake_9x275.xml` (`9×275 GeV`), `npsim 1.10.0` (`--outputConfig.useRNTuple true --hepmc3.useHepMC3 true --physics.alternativeStableStatuses 1 --physics.alternativeDecayStatuses 2`), and `eicrecon 1.44.0` (`-Ppodio:output_backend=rntuple` producing `.eicrecon.edm4eic.rnt.root`).
2. **Afterburner (`abconv`) Presets**: `ip6_ep_130x9` (`9x130`), `ip6_hiacc_275x9` (`9x275-hiacc`), and `ip6_hidiv_275x9` (`9x275-hidiv`), imparting the $-25\text{ mrad}$ horizontal proton crossing angle in IP6.
3. **As-Produced OSDF $(Q^2, W)$ Phase Space**: Direct `MCParticles` audit of JLab OSDF `USER_TEST/upsilon-1M/exclusive-Upsilon*` (`26.12.0`) and `USER_TEST/exclusive-Upsilon1S-hiacc-Ditau` (`26.12.1`) confirmed full-$W_{\gamma p}$ coverage (`W_MIN = -1, W_MAX = -1`) with $Q^{2} \in [0, 1.0]\text{ GeV}^{2}$ for $\Upsilon(1\text{S})$ and $Q^{2} \in [0, 0.01]\text{ GeV}^{2}$ for $\Upsilon(2\text{S}, 3\text{S})$. Both exact-parity cards and uniform $Q^{2} \in [0, 1.0]\text{ GeV}^{2}$ companion cards for `2S`/`3S` (plus $Q^{2}_{e} \in [0, 10.0]\text{ GeV}^{2}$ two-photon companions) are committed under [`production/cards/ditau_backgrounds_26.12.1/`](../production/cards/ditau_backgrounds_26.12.1/README.md).
4. **`orderA` Genealogy & Inclusive Resonance Decays**: [`normalize_hepmc3.cc`](../production/ditau_pilots/src/normalize_hepmc3.cc) normalizes `CepGen` and `eSTARlight` outputs to the `26.12.1` `orderA` convention (`status = 4` beams, `status = 13` virtual photons, explicit `status = 2` vector-meson or $\tau^{\pm}$ mothers, `status = 1` final particles with $c\tau < 10\text{ mm}$ decayed via `Pythia 8.316` so $\omega \to \pi^{+}\pi^{-}\pi^{0}$, $\phi \to K_{L}K_{S}/3\pi$, $J/\psi \to \text{hadrons}$, $\psi(2\text{S}) \to J/\psi\,\pi^{+}\pi^{-}$, and all $\tau^{\pm}$ decay modes are faithfully simulated).

---

## 2. Direct Resonant Dileptons ($\Upsilon(1\text{S}, 2\text{S}, 3\text{S}) \to e^{+}e^{-}, \mu^{+}\mu^{-}$)

![Direct resonant Upsilon(1S,2S,3S) -> e+e- (26.12.0 OSDF) vs mu+mu- (26.12.1) feed-in into ditau selections](plots/ditau_pilots/overview_upsilon_dilepton_feedin.png)

### A. Immediate $e^{+}e^{-} \to \tau\tau(ee, eh)$ Feed-In from Existing `26.12.0` OSDF RECO Files

Streaming `1,000` reconstructed RNTuple events per dataset across all nine `USER_TEST/upsilon-1M/exclusive-Upsilon{1S,2S,3S}{,-hiacc,-hidiv}` (`26.12.0`) samples quantifies direct dielectron feed-in into the 2-prong ditau kinematic region ($1.5 \le m_{\text{vis}} \le 8.5\text{ GeV}$, acoplanarity $A_{\phi} = 1 - |\Delta\phi|/\pi > 0.01$, central tracks $p_{T} > 0.2\text{ GeV}$, electron ID $0.70 \le E_{\text{ECAL}}/p \le 1.30$):

| Existing `26.12.0` OSDF Sample | $\sigma \cdot \mathcal{B}_{ee}$ [pb] | $\mathcal{L}$ [$\text{fb}^{-1}$] | $m_{\text{vis,med}}$ [GeV] | `ditau_kin(ee)` frac | `ditau_kin(eh)` frac | Expected `ee` feed-in | Expected `eh` feed-in | Proton-tagged `ditau_kin` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `Upsilon1S_ee_9x130` | `0.119685` | `10.0` | `9.435` | `0.6%` (`6/1000`) | `3.4%` (`34/1000`) | `7.18` | `40.69` | `23.94` |
| `Upsilon2S_ee_9x130` | `0.029297` | `10.0` | `9.993` | `0.1%` (`1/1000`) | `2.0%` (`20/1000`) | `0.29` | `5.86` | `2.93` |
| `Upsilon3S_ee_9x130` | `0.023447` | `10.0` | `10.317` | `0.2%` (`2/1000`) | `2.4%` (`24/1000`) | `0.47` | `5.63` | `1.88` |
| `Upsilon1S_ee_9x275-hiacc` | `0.210136` | `2.5` | `9.420` | `1.2%` (`12/1000`) | `4.8%` (`48/1000`) | `6.30` | `25.22` | `27.84` |
| `Upsilon2S_ee_9x275-hiacc` | `0.053133` | `2.5` | `9.990` | `0.5%` (`5/1000`) | `3.9%` (`39/1000`) | `0.66` | `5.18` | `5.18` |
| `Upsilon3S_ee_9x275-hiacc` | `0.042969` | `2.5` | `10.317` | `0.3%` (`3/1000`) | `3.6%` (`36/1000`) | `0.32` | `3.87` | `3.98` |
| `Upsilon1S_ee_9x275-hidiv` | `0.210136` | `2.5` | `9.417` | `0.9%` (`9/1000`) | `6.8%` (`68/1000`) | `4.73` | `35.72` | `32.57` |
| `Upsilon2S_ee_9x275-hidiv` | `0.053133` | `2.5` | `9.993` | `0.3%` (`3/1000`) | `2.6%` (`26/1000`) | `0.40` | `3.45` | `3.99` |
| `Upsilon3S_ee_9x275-hidiv` | `0.042969` | `2.5` | `10.319` | `0.1%` (`1/1000`) | `3.0%` (`30/1000`) | `0.11` | `3.22` | `3.01` |

For comparison, the `26.12.1` OSDF `exclusive-Upsilon1S-hiacc-Ditau` reference signal ($\sigma \cdot \mathcal{B}_{\tau\tau} = 0.22955\text{ pb}$, $573.9$ produced at $2.5\text{ fb}^{-1}$) yields `235.9` reconstructed 2-prong events in `ditau_kin` (`6.89` in `ee`, `46.48` in `eh`, `6.89` in `mumu`, `48.78` in `muh`, `110.18` in `hh`, and `160.7` with a far-forward proton tag) plus `54.0` 4-prong ($1\times 3$) events. Tracker bremsstrahlung and single-leg ECAL cluster-matching losses from $\Upsilon(1\text{S}+2\text{S}+3\text{S}) \to e^{+}e^{-}$ therefore contribute **$7.29$ `ee` feed-in events** ($\sim 106\%$ of the $\Upsilon(1\text{S})\to\tau\tau(ee)$ signal) and **$34.26$ `eh` feed-in events** ($\sim 74\%$ of the $\Upsilon(1\text{S})\to\tau\tau(eh)$ signal) at `9x275-hiacc`—and are **not** removed by double-tagged recoil mass $(k + P - k' - P')^{2} = M_{\Upsilon}^{2}$, motivating bremsstrahlung photon recovery and tighter $E/p$ + missing-$p_{T}$ cuts in the electron channels.

### B. Matching `26.12.1` $\Upsilon(1\text{S}, 2\text{S}, 3\text{S}) \to \mu^{+}\mu^{-}$ Pilot Samples

In contrast to electrons, muons undergo minimal tracker bremsstrahlung. Across all nine `26.12.1` `eSTARlight` + `abconv` pilots (`500` events each) and five full `26.12.1` `npsim` + `eicrecon` RNTuple Sim/Reco channels (`100` Geant4+EICrecon events across `Upsilon1S_mumu_{9x130,9x275-hiacc,9x275-hidiv}` and `Upsilon{2S,3S}_mumu_9x275-hiacc`), reconstructed opposite-sign 2-prong dimuons remain sharply peaked at $m_{\text{vis,med}} = 9.42\text{–}9.45\text{ GeV}$ (`1S`), $10.00\text{ GeV}$ (`2S`), and $10.38\text{ GeV}$ (`3S`) with **`0 / 100` events** entering `ditau_kin` ($<1\%$ feed-in into $\mu\mu / \mu h$).

---

## 3. Irreducible Non-Resonant Two-Photon Continuum ($ep \to e'p'\gamma^{*}\gamma^{*} \to e'p'\tau^{+}\tau^{-}$)

![Irreducible non-resonant ep -> e'p' gamma* gamma* -> e'p' tau+ tau- continuum vs resonant Upsilon(1S) -> tau+ tau-](plots/ditau_pilots/overview_gg_ditau_continuum.png)

Generated with `CepGen` (`lpair` exact 4-body Vermaseren QED amplitude, Sachs dipole proton form factor + point-like electron) and `Pythia 8.316` $\tau^{\pm}$ decays across the matching photoproduction virtuality range $Q^{2}_{e} \in [0, 1.0]\text{ GeV}^{2}$ ($Q^{2}_{p} \le 10\text{ GeV}^{2}$):

| `26.12.1` Pilot Sample | $\sigma$ [pb] | Ratio to $\Upsilon(1\text{S})\to\tau\tau$ | Truth $M_{\text{recoil,med}}$ [GeV] | Truth frac in $M_{\text{recoil}} \in [8.5, 11.0]\text{ GeV}$ | `26.12.1` RECO `ditau_kin` (at $\mathcal{L}$) | `ditau_kin` + $p'$-tag (at $\mathcal{L}$) | Double-tagged $\Upsilon$ recoil (`[8.5, 11.0] GeV`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `gg_ditau_continuum_9x130` ($M_{\tau\tau} \ge 2m_{\tau}$) | `20.89 ± 0.03` | **`160×`** | `5.343` | `6.40%` | `1/20` (`10.4k` at $10\text{ fb}^{-1}$) | `0/20` | **`0/20`** |
| `gg_ditau_continuum_9x275-hiacc` ($M_{\tau\tau} \ge 2m_{\tau}$) | `33.14 ± 0.05` | **`144×`** | `5.453` | `6.80%` | `7/20` (`29.0k` at $2.5\text{ fb}^{-1}$) | `3/20` (`12.4k`) | **`0/20`** |
| `gg_ditau_continuum_9x275-hidiv` ($M_{\tau\tau} \ge 2m_{\tau}$) | `33.14 ± 0.05` | **`144×`** | `5.453` | `6.80%` | *(EVGEN+`abconv` verified)* | — | — |
| `gg_ditau_m6up_9x275-hiacc` ($M_{\tau\tau} \ge 6.0\text{ GeV}$) | `13.07 ± 0.02` | **`57×`** | `7.853` | `22.44%` | `5/20` (`8.17k` at $2.5\text{ fb}^{-1}$) | `2/20` (`3.27k`) | **`0/20`** |

Before double-tagged recoil-mass selection, non-resonant $\gamma^{*}\gamma^{*} \to \tau^{+}\tau^{-}$ dominates over resonant $\Upsilon(1\text{S}) \to \tau^{+}\tau^{-}$ by **$\sim 77\text{–}123\times$** in reconstructed `26.12.1` `ditau_kin` yield (`29.0k` inclusive / `12.4k` proton-tagged continuum events vs `235.9` / `160.7` signal events at $2.5\text{ fb}^{-1}$). Requiring double-tagged recoil mass $M_{\text{recoil}} = \sqrt{(k + P - k' - P')^{2}}$ near $M_{\Upsilon}$ rejects `93.2%` of the continuum already in a wide $[8.5, 11.0]\text{ GeV}$ window (`~98.8%` in a $\pm 250\text{ MeV}$ $\Upsilon(1\text{S})$ window), leaving `0/60` surviving reconstructed pilot events.

---

## 4. Exclusive Vector Mesons, Multi-Pion Photoproduction, and Low-$Q^{2}$ DIS

![Exclusive vector mesons, multi-pion photoproduction, and low-Q2 DIS backgrounds validation](plots/ditau_pilots/overview_hadronic_photoprod_dis.png)

All 36 hadronic/photoproduction/DIS catalog configurations (`500` EVGEN+`abconv` events each across `9x130`, `9x275-hiacc`, and `9x275-hidiv`) and 9 full `26.12.1` `npsim` + `eicrecon` RNTuple Sim/Reco pilots (`9x275-hiacc`) were executed and validated:

| `26.12.1` Pilot Sample (`9x275-hiacc` shown; `9x130` & `hidiv` in JSON) | Generator | $\sigma$ (`9x275` / `9x130`) [pb] | Truth $M_{\text{recoil,med}}$ [GeV] | Truth frac in $[8.5, 11.0]\text{ GeV}$ | Truth 2-prong / 4-prong | `26.12.1` RECO $p'$-tag | `26.12.1` RECO `ditau_kin` | Double-tagged $\Upsilon$ recoil |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `rho0_pipi_9x275-hiacc` | `eSTARlight` | `4.404e6` / `3.816e6` | `0.792` | `0.0%` | `50.8%` / `0.0%` | `8/20` | `0/20` ($m_{\text{vis,med}} = 0.76\text{ GeV}$) | **`0/20`** |
| `omega_incl_9x275-hiacc` | `eSTARlight+Py8` | `7.458e5` / `6.674e5` | `0.783` | `0.0%` | `18.4%` / `0.0%` | `14/20` | `0/20` | **`0/20`** |
| `phi_incl_9x275-hiacc` | `eSTARlight+Py8` | `1.989e5` / `1.646e5` | `1.020` | `0.0%` | `16.2%` / `0.0%` | `12/20` | `0/20` | **`0/20`** |
| `Jpsi_mumu_9x275-hiacc` | `eSTARlight` | `369.2` / `254.7` | `3.097` | `0.0%` | `90.4%` / `0.0%` | `12/20` | `15/20` ($m_{\text{vis,med}} = 3.10\text{ GeV}$) | **`0/20`** |
| `Jpsi_incl_9x275-hiacc` | `eSTARlight+Py8` | `6193` / `4273` | `3.097` | `0.0%` | `38.8%` / `19.4%` | `14/20` | `0/20` (`1/20` 4-prong) | **`0/20`** |
| `psi2S_incl_9x275-hiacc` | `eSTARlight+Py8` | `985.2` / `669.5` | `3.686` | `0.0%` | `24.6%` / `24.0%` | `14/20` | `3/20` (`2/20` 4-prong) | **`0/20`** |
| `diffractive_multipion_9x275-hiacc` ($Q^{2} \le 1\text{ GeV}^{2}$) | `Pythia 8.316` | `1.451e6` / `1.079e6` | `3.021` | `5.00%` | `34.4%` / `9.4%` | `14/20` | `1/20` | **`0/20`** |
| `photoprod_multipion_9x275-hiacc` ($Q^{2} \le 1\text{ GeV}^{2}$) | `Pythia 8.316` | `2.681e7` / `1.973e7` | `11.867` | `10.89%` | `11.8%` / `11.0%` | `1/20` | `0/20` (`2/20` 4-prong) | **`0/20`** |
| `lowQ2_DIS_9x275-hiacc` ($1 \le Q^{2} \le 10\text{ GeV}^{2}$) | `Pythia 8.316` | `5.430e5` / `4.416e5` | `4.796` | `6.42%` | `15.6%` / `7.8%` | `0/20` | `1/20` (`1/20` 4-prong) | **`0/20`** |

Key takeaways from the hadronic and photoproduction pilots:
- **Light vector mesons ($\rho^{0}, \omega, \phi$)** sit below the $m_{\text{vis}} \ge 1.5\text{ GeV}$ threshold and have $M_{\text{recoil}} \le 1.02\text{ GeV}$ (`0%` overlap with the $\Upsilon$ recoil-mass window).
- **Charmonia ($J/\psi, \psi(2\text{S})$)** lie directly inside $1.5 \le m_{\text{vis}} \le 8.5\text{ GeV}$ (and $\psi(2\text{S}) \to J/\psi\,\pi^{+}\pi^{-}$ populates 4-prong $1\times 3$ topologies), entering single-tagged/untagged ditau selections at $\mathcal{O}(10^{5})\text{ events}$ per $2.5\text{ fb}^{-1}$, but are **completely eliminated (`0%` truth, `0/40` reco)** by double-tagged $\Upsilon$ recoil-mass selection ($M_{\text{recoil}} = 3.10\text{–}3.69\text{ GeV}$) combined with narrow $J/\psi, \psi(2\text{S})$ dilepton vetoes.
- **Intact-proton diffractive multi-pion photoproduction** ($ep \to e'p'X_{\text{multi-}\pi}$, `SoftQCD:singleDiffractiveAX = on`, replacing `eSTARlight` `PROD_PID = 999` which is commented out in stock `estarlight-1.2.0` inside `eic_xl:26.12.1-stable`) carries a continuous $1/M_{X}^{2}$ spectrum with `5.0%` falling inside $M_{\text{recoil}} \in [8.5, 11.0]\text{ GeV}$ alongside a genuine Roman-Pot recoil proton (`14/20`), making neutral-calorimeter exclusivity vetoes ($\sum E_{\text{neutral}}^{\text{unmatched}}$ from $\pi^{0} \to \gamma\gamma$) essential for the hadronic $\tau_{h}\tau_{h}$ and $1\times 3$ channels.
- **Inclusive photoproduction and low-$Q^{2}$ NC DIS** break up the proton (`1/20` and `0/20` Roman-Pot tag survival, respectively) and are strongly suppressed by far-forward proton tagging plus strict 2- or 4-track central exclusivity.

---

## 5. Per-Sample & Per-Process Validation Figure Atlas

Each 6-panel validation sheet below overlays all beam/optics settings (`9x130`, `9x275-hiacc`, `9x275-hidiv`) for that physics process—showing `(a)` scattered-electron virtuality $\log_{10}(Q^{2})$, `(b)` $\gamma^{*}p$ energy $W_{\gamma p}$, `(c)` truth double-tagged recoil mass $\sqrt{(k+P-k'-P')^{2}}$, `(d)` central charged-prong multiplicity $N_{\text{chg}}$, `(e)` opposite-sign 2-prong visible mass $m_{\text{vis}}$ (`26.12.1` EICrecon RNTuple vs truth and $\Upsilon(1\text{S})\to\tau\tau$ reference), and `(f)` `26.12.1` EICrecon RNTuple selection cutflow (or central $\eta$ acceptance). Individual 4-panel cards for each of the 49 sample IDs are also written to `work/ditau_pilots/plots/per_sample/<sample_id>.png` by [`plot_pilots.py`](../production/ditau_pilots/plot_pilots.py).

### A. Direct Resonant $\Upsilon(1\text{S}, 2\text{S}, 3\text{S}) \to \mu^{+}\mu^{-}$ (`26.12.1`)
- [`Upsilon1S_mumu.png`](plots/ditau_pilots/processes/Upsilon1S_mumu.png) — $\Upsilon(1\text{S}) \to \mu^{+}\mu^{-}$ (`9x130`, `9x275-hiacc`, `9x275-hidiv` truth + full `26.12.1` RNTuple RECO)
- [`Upsilon2S_mumu.png`](plots/ditau_pilots/processes/Upsilon2S_mumu.png) — $\Upsilon(2\text{S}) \to \mu^{+}\mu^{-}$ (`9x130`, `9x275-hiacc` RECO, `9x275-hidiv`)
- [`Upsilon3S_mumu.png`](plots/ditau_pilots/processes/Upsilon3S_mumu.png) — $\Upsilon(3\text{S}) \to \mu^{+}\mu^{-}$ (`9x130`, `9x275-hiacc` RECO, `9x275-hidiv`)

![Upsilon(1S) -> mu+mu- multi-setting 26.12.1 validation](plots/ditau_pilots/processes/Upsilon1S_mumu.png)
![Upsilon(2S) -> mu+mu- multi-setting 26.12.1 validation](plots/ditau_pilots/processes/Upsilon2S_mumu.png)
![Upsilon(3S) -> mu+mu- multi-setting 26.12.1 validation](plots/ditau_pilots/processes/Upsilon3S_mumu.png)

### B. Irreducible Two-Photon Continuum $ep \to e'p'\gamma^{*}\gamma^{*} \to e'p'\tau^{+}\tau^{-}$ (`26.12.1`)
- [`gg_ditau_continuum.png`](plots/ditau_pilots/processes/gg_ditau_continuum.png) — Full phase space $M_{\tau\tau} \ge 2m_{\tau}$, $Q^{2}_{e} \in [0, 1]\text{ GeV}^{2}$ (`9x130` RECO, `9x275-hiacc` RECO, `9x275-hidiv`)
- [`gg_ditau_m6up.png`](plots/ditau_pilots/processes/gg_ditau_m6up.png) — High-mass $\Upsilon$-region companion $M_{\tau\tau} \ge 6\text{ GeV}$ (`9x275-hiacc` RECO)

![Non-resonant two-photon ditau continuum multi-setting 26.12.1 validation](plots/ditau_pilots/processes/gg_ditau_continuum.png)
![High-mass M >= 6 GeV two-photon ditau continuum 26.12.1 validation](plots/ditau_pilots/processes/gg_ditau_m6up.png)

### C. Coherent Vector Mesons: $\rho^{0}, \omega, \phi, J/\psi(1\text{S}), \psi(2\text{S})$ (`26.12.1`)
- [`rho0_pipi.png`](plots/ditau_pilots/processes/rho0_pipi.png) — $\rho^{0}(770) \to \pi^{+}\pi^{-}$
- [`omega_incl.png`](plots/ditau_pilots/processes/omega_incl.png) — $\omega(782) \to \text{inclusive}$ ($\pi^{+}\pi^{-}\pi^{0}, \pi^{0}\gamma, \pi^{+}\pi^{-}$)
- [`phi_incl.png`](plots/ditau_pilots/processes/phi_incl.png) — $\phi(1020) \to \text{inclusive}$ ($K^{+}K^{-}, K_{L}K_{S}, 3\pi$)
- [`Jpsi_ee.png`](plots/ditau_pilots/processes/Jpsi_ee.png), [`Jpsi_mumu.png`](plots/ditau_pilots/processes/Jpsi_mumu.png), [`Jpsi_incl.png`](plots/ditau_pilots/processes/Jpsi_incl.png) — $J/\psi(1\text{S}) \to e^{+}e^{-}, \mu^{+}\mu^{-}, \text{inclusive}$
- [`psi2S_ee.png`](plots/ditau_pilots/processes/psi2S_ee.png), [`psi2S_mumu.png`](plots/ditau_pilots/processes/psi2S_mumu.png), [`psi2S_incl.png`](plots/ditau_pilots/processes/psi2S_incl.png) — $\psi(2\text{S}) \to e^{+}e^{-}, \mu^{+}\mu^{-}, \text{inclusive}$

![rho0 -> pi+pi- multi-setting 26.12.1 validation](plots/ditau_pilots/processes/rho0_pipi.png)
![omega -> inclusive multi-setting 26.12.1 validation](plots/ditau_pilots/processes/omega_incl.png)
![phi -> inclusive multi-setting 26.12.1 validation](plots/ditau_pilots/processes/phi_incl.png)
![J/psi -> mu+mu- multi-setting 26.12.1 validation](plots/ditau_pilots/processes/Jpsi_mumu.png)
![J/psi -> inclusive multi-setting 26.12.1 validation](plots/ditau_pilots/processes/Jpsi_incl.png)
![psi(2S) -> inclusive multi-setting 26.12.1 validation](plots/ditau_pilots/processes/psi2S_incl.png)

### D. Multi-Pion Photoproduction & Low-$Q^{2}$ NC DIS (`26.12.1`)
- [`diffractive_multipion.png`](plots/ditau_pilots/processes/diffractive_multipion.png) — Intact-proton diffractive multi-pion photoproduction ($ep \to e'p'X_{\text{multi-}\pi}$, $Q^{2} \le 1\text{ GeV}^{2}$)
- [`photoprod_multipion.png`](plots/ditau_pilots/processes/photoprod_multipion.png) — Inclusive & diffractive multi-pion photoproduction ($Q^{2} \le 1\text{ GeV}^{2}$)
- [`lowQ2_DIS.png`](plots/ditau_pilots/processes/lowQ2_DIS.png) — Low-$Q^{2}$ neutral-current DIS ($1 \le Q^{2} \le 10\text{ GeV}^{2}$)

![Intact-proton diffractive multi-pion photoproduction 26.12.1 validation](plots/ditau_pilots/processes/diffractive_multipion.png)
![Inclusive and diffractive multi-pion photoproduction 26.12.1 validation](plots/ditau_pilots/processes/photoprod_multipion.png)
![Low-Q2 neutral-current DIS 26.12.1 validation](plots/ditau_pilots/processes/lowQ2_DIS.png)

---

## 6. Reproducing the Cards, `26.12.1` Pilots, Validation, and Plots

```bash
# 1. Regenerate or verify all 39 deterministic 26.12.1 steering cards
python3 production/ditau_pilots/catalog.py --write-cards

# 2. Run 500-event EVGEN + orderA normalization + abconv across all 49 catalog samples
python3 production/ditau_pilots/run_pilot.py --all-evgen --evgen-events 500 --jobs 4

# 3. Run full 26.12.1 Geant4 (npsim) + eicrecon (ROOT::RNTuple) across the 17 representative channels
python3 production/ditau_pilots/run_pilot.py \
  --default-pilots --evgen-events 500 --reuse-evgen \
  --simreco --simreco-events 20 --jobs 3 --threads 2

# 4. Validate all truth trees, 26.12.1 RNTuples, and live OSDF 26.12.0/26.12.1 reference samples
python3 production/ditau_pilots/validate_pilots.py --osdf-events 1000

# 5. Render all 49 per-sample cards, 17 multi-setting process sheets, and 4 overview figures
python3 production/ditau_pilots/plot_pilots.py --osdf-events 1000
```
