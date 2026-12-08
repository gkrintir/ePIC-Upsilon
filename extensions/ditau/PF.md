# What particle flow measures in this production

The central energy-flow sum and the two beam tags give an event-level check on the **combined invisible momentum**. They do not resolve either tau's neutrinos individually. At the primary tau decays, an ordinary hadron–hadron event contains two neutrinos, a lepton–hadron event three, and a lepton–lepton event four. Other unobserved particles and the detector response also enter the measured imbalance. See the [PDG tau-decay review](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-tau-branching-fractions.pdf).

## Which ePIC collections are usable

The [collaboration's January 2026 status report, slide 13](https://indico.bnl.gov/event/30532/contributions/118925/attachments/67577/116168/ePIC%20Software%20and%20Simulation%20Campaigns.pdf#page=13) describes staged development of energy flow and particle flow. The implementations below were checked against the public EICrecon snapshot `23ce21ab` from 7 December 2026 and then against the actual branches in the three signal files. The [first 9×130 production log](https://dtn2304.jlab.org:8443/jlab-osdf-ro/eic/EPIC/work/USER_TEST/upsilon-1M/exclusive-Upsilon1S-Ditau/FILE/eic_slight_Upsilon1S_9To130_ip6_ep_130x10_0/plain/LOG/eic_slight_Upsilon1S_9To130_ip6_ep_130x10_0.0000.log.tar.gz) records JANA loading the particle_flow, pid_lut, LOWQ2, RPOTS and FOFFMTRK plugins. The software snapshot documents the algorithms. The pilot files do not independently establish the exact EICrecon build hash.

| Product | Inputs and implication for this analysis |
|---|---|
| EFZero | [The EFZero producer](https://github.com/eic/EICrecon/blob/23ce21ab520021df3763e004b6828a70be8bbb29/src/global/particle_flow/particle_flow.cc#L49-L98) combines `ReconstructedChargedParticles` with `ReconstructedNeutralParticlesZero`. The latter uses ECAL clusters left unmatched by reconstructed track–cluster matching. [ClustersToParticles](https://github.com/eic/EICrecon/blob/23ce21ab520021df3763e004b6828a70be8bbb29/src/algorithms/reco/ClustersToParticles.cc#L22-L78) assigns their energy and direction with a fixed mass hypothesis and separately stores simulation associations. The [default hypothesis](https://github.com/eic/EICrecon/blob/23ce21ab520021df3763e004b6828a70be8bbb29/src/algorithms/reco/ClustersToParticlesConfig.h) is a photon. The detector sum includes these constituents once. |
| Legacy `ReconstructedParticles` | [The older matching chain](https://github.com/eic/EICrecon/blob/23ce21ab520021df3763e004b6828a70be8bbb29/src/global/reco/reco.cc#L94-L110) consumes MC track and cluster associations. Its neutral objects are excluded here. Adding standalone ECAL or HCAL cluster energies to EFZero could count charged showers twice. |
| PFAlpha | [The regional reconstruction](https://github.com/eic/EICrecon/blob/23ce21ab520021df3763e004b6828a70be8bbb29/src/global/particle_flow/particle_flow.cc#L350-L499) includes expected charged deposits, subtraction of matched calorimeter energy and neutral-candidate formation. Regional neutral candidates exist in all three pilot files. All have stored PDG 0 in this check. Their presence alone gives neither a photon/neutral-hadron classification nor the response of a calibrated global neutral-hadron measurement. Switching to PFAlpha would require comparing constituent sharing and energy response against EFZero. |
| Low-$Q^2$ electron and recoil proton | [The charged-particle producer](https://github.com/eic/EICrecon/blob/23ce21ab520021df3763e004b6828a70be8bbb29/src/global/pid_lut/pid_lut.cc#L187-L199) includes low-angle tagger electrons. Remove exact copies of tagged electrons from the central sum. Add the separate lab-frame RP/OMD proton tag for exclusive closure. Roman-pot and off-momentum tracks are separate collections from central tracking. |

EFZero has no explicit HCAL-only neutron or $K_L^0$ constituent in this configuration. A neutral hadron depositing energy in ECAL can instead contribute under the photon hypothesis. Stored charged-particle PID is a simulation product. Unknown PID and muon-like tracks still contribute their measured four-vectors. No truth association, tau-candidate PID selection or kinematic fit enters the energy-flow sum.

## Reproducible observables

Every event includes the lab-frame four-vector $P_{\mathrm{central}}$ in `pf_balance` (component order `px, py, pz, E`, in GeV). It sums stored four-vectors for all charged entries except the identified tagger copies and all unmatched EFZero neutral entries. It is independent of the tau-leg acceptance cuts and of the choice to dress the legs with photons. Adding the reconstructed tau legs a second time would double count their constituents.

With a unique backward tagger electron and a unique RP/OMD proton,

$$
P_{\mathrm{miss}} = k + p - k'_{\mathrm{tag}} - p'_{\mathrm{tag}} - P_{\mathrm{central}} .
$$

Use the nominal beams, including the 25 mrad horizontal proton crossing angle. Save the transverse magnitude $p_{T,\mathrm{miss}}$ and signed $P_{\mathrm{miss}}^2$. Allow negative measured mass squared. Missing or multiple tags, invalid constituent energies, and possible residual track/tag duplicates leave the tagged quantities undefined. The overlap veto tests same-charge detector candidates with opening angle below 10 mrad and momentum magnitudes agreeing within 10%. It fired in none of the three initial files.

The **inclusive recoil** $(k+p-k'-p')^2$ in `detector_kinematics.missing_mass2` measures the whole produced system, including all visible tau daughters. The **energy-flow imbalance** $P_{\mathrm{miss}}^2$ in `pf_balance.missing_mass2` subtracts the central visible system as well. Neither quantity is the invariant mass of an individual neutrino. Beam smearing, tagging resolution, lost tracks, forward activity, photon/neutral-hadron response and acceptance losses contribute to the latter. There is no per-event truth correction.

## First-file checks

These are unweighted signal simulations, 1,000 generated events from the first file of each optics sample in the pinned catalogue. The imbalance requires only two tags, without a tau-candidate requirement. In the truth comparison below, $\vec p_{T,\nu}$ is the vector sum of generator-final neutrinos. Their momenta never enter reconstruction.

| Diagnostic | 9×130 | 9×275 high acceptance | 9×275 high divergence |
|---|---:|---:|---:|
| Unmatched ECAL candidates, all assigned photon hypothesis | 1,495 | 1,764 | 1,749 |
| Events with a unique double tag and usable imbalance | 172 | 240 | 229 |
| Median measured missing transverse momentum, GeV | 1.35 | 1.22 | 1.28 |
| Median magnitude of the transverse vector difference from generated neutrinos, GeV | 0.59 | 0.59 | 0.61 |
| Events with negative measured missing mass squared | 21 | 12 | 21 |

As an independent collection check, adding the embedded tagger copies back to the central four-vector reproduces the component-wise sum of stored `ReconstructedParticlesZero` to within $3\times10^{-5}$ GeV across all 3,000 events (single-precision stored coordinates and different summation order). The tables characterize this signal pilot only. They establish no background rejection or analysis-grade neutrino resolution.
