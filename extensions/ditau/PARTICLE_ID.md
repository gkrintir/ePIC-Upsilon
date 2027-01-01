# Identifying muons, pions and electrons in the ditau samples

**Practical conclusion.** The stored ePIC charged-particle PID can label electrons, pions and kaons, but the lookup used here has no muon hypothesis. A muonic τ decay can therefore be present when none of the reconstructed tracks is labelled as a muon. The optional low-deposit selection opens all six reconstructed channels. It also classifies some pions as muons. Use it to study migrations and the detector inputs needed for a better selection.

## What public studies establish

| Evidence | Relevance to this production |
|---|---|
| Andrew Hurley's [POETIC presentation, pp. 7–8](https://indico.jlab.org/event/871/contributions/16019/attachments/12199/19314/Hurley_POETIC_CLFV_BSM.pdf#page=7) shows single-particle muon/pion discriminants and compares input variables. The [November 2025 ePIC HCal discussion](https://indico.bnl.gov/event/30574/?view=standard_numbered) describes the barrel study using equal numbers of single μ and π, ECAL and HCAL energy divided by track momentum, and shower shape. The tested cut was a positive log likelihood ratio. The historical study had yet to include track–cluster matching. | The same detector observables motivate a calorimeter test. The present cuts use energy ratios only. We found no released, campaign-matched Hurley likelihood templates or executable weights in the linked material. Its plotted purity for an equal mixture cannot be used as the purity of selected τ decays. |
| The [January 2026 ePIC report, p. 3](https://indico.bnl.gov/event/30532/contributions/118840/attachments/67685/116302/ePIC_BSMEW_Jan2026_v2.pdf#page=3) summarizes Hurley's July 2025 simulation. The six plotted directions are η = 0, −0.18, −0.36, −0.55, −0.76 and −1.01, with total momentum from 1 to 15 GeV. The authors quote typically 90–98% μ efficiency above 3 GeV. The pion misidentification curves are strongly momentum dependent and several exceed 10% at low momentum. | This is evidence for barrel separation under the published selections. It gives no per-track calibration for this campaign, for the opposite hemisphere or for the bulk of soft τ daughters. The high-pT cut in Hurley’s separate CLFV event example is specific to that search. |
| J. Kim et al., [Sec. 4.7.2, Figs. 30–34](https://arxiv.org/html/2602.04636v1#S4.SS7.SSS2), studied ePIC-like forward EM and hadronic calorimeters. They used ECAL energy and hit counts and the longitudinal HCAL response. Fig. 31 tests η = 1.74 and 2.44. MIP-like pion showers survive, and a large pion flux limits purity. The authors also estimate low-momentum μ/π separation with forward time of flight and dRICH under specific resolution assumptions. | Forward and barrel results use different observables and classifiers. Neither the published neural-network threshold nor the analytic time-of-flight/RICH estimate constitutes a PID tag in these RNTuples. The dedicated KLM system in [Sec. 4.7.3](https://arxiv.org/html/2602.04636v1#S4.SS7.SSS3) is a proposal for a second EIC detector. No KLM information is used here. |
| The [ePIC PID overview](https://arxiv.org/abs/2410.20410) describes TOF, barrel hpDIRC, backward pfRICH and forward dRICH for hadron identification and low-momentum e/π separation. H. Klest et al., [JINST 20 (2025) P07028](https://doi.org/10.1088/1748-0221/20/07/P07028), studied 4–10 GeV electrons and pions with a Pb/scintillating-fibre prototype and found longitudinal shower information useful. | Pion tagging and electron rejection depend on momentum, detector region and available observables. The prototype result is a benchmark for part of the barrel calorimeter. This analysis does not apply it as an efficiency curve to the soft pion/electron spectra. |

Public analysis code is available for related cross-checks. The [ePIC nHCAL dimuon photoproduction benchmark](https://github.com/eic/detector_benchmarks/tree/337a676ce9d16ee3e2945b99d8043885cd13199b/benchmarks/nhcal_dimuon_photoproduction) compares track projections with reconstructed endcap HCAL hits and examines layer residuals and energies. The [forward HCAL insert single-muon benchmark](https://github.com/eic/detector_benchmarks/tree/337a676ce9d16ee3e2945b99d8043885cd13199b/benchmarks/insert_muon) uses simulated energy deposits. These are useful starting points for validating detector response in their regions. They do not supply the barrel μ/π likelihood templates.

### How much of the barrel study overlaps these events?

The table uses all stable generated charged μ and π descendants of the two τ leptons in the [three first catalogue files](VARIATIONS.md), before acceptance, track finding or PID. Numbers in parentheses are the 10th and 90th percentiles of the individual daughter **lab momentum** in GeV. The last column counts muons with 3 < p ≤ 15 GeV and −1.01 ≤ η ≤ 0. This rectangle encloses the published high-momentum scan points. It only estimates kinematic overlap.

| First file (1,000 events each) | Muons | Median μ p (10th–90th) | Charged pions | Median π p (10th–90th) | μ in rectangle |
|---|---:|---:|---:|---:|---:|
| 9×130 | 344 | 1.67 (0.40–4.34) | 1,879 | 1.35 (0.35–4.20) | 9 |
| 9×275 high acceptance | 353 | 2.17 (0.53–6.98) | 1,849 | 1.43 (0.35–5.78) | 7 |
| 9×275 high divergence | 353 | 2.17 (0.53–6.98) | 1,849 | 1.43 (0.35–5.78) | 7 |

To reproduce the table, read each file with [reader.iter_events](reader.py), classify with `allow_slight_vertex=True` in [truth.py](truth.py), and take `particles[i]` for the two legs' `visible_indices`. Keep |PDG| = 13 or 211. Compute p = √(pT² + pz²), η = asinh(pz/pT), and unweighted per-species percentiles. The two 9×275 optics samples share the generated truth distribution in these files.

## Which information enters the analysis?

- The [EICrecon registration](https://github.com/eic/EICrecon/blob/23ce21ab520021df3763e004b6828a70be8bbb29/src/global/pid_lut/pid_lut.cc) and [PIDLookup implementation](https://github.com/eic/EICrecon/blob/23ce21ab520021df3763e004b6828a70be8bbb29/src/algorithms/pid_lut/PIDLookup.cc) identify the source of the charged-particle PDG hypotheses. These tables use the associated true species and reconstructed kinematics to simulate the e/π/K/p response. PID 0 stays unidentified. Using a truth muon directly in a candidate would count a different selection.
- The [low-deposit profile](calo.py) considers stored π or unidentified charged tracks with p ≥ 0.8 GeV, positive matched HCAL energy below 0.35p and matched ECAL energy below 0.25p. No ECAL match means no **matched** energy. A missing HCAL match cannot pass. Shared cluster energies and invalid links cannot establish a usable deposit. Check losses from stopping tracks, showering particles, missing associations and shared showers separately. These thresholds are exploratory.
- The [hadronic leg](reco.py) accepts charged π/K hypotheses in one-, three- or five-prong configurations with net charge ±1. It does not identify the hadronic resonance. Unmatched EFZero photon candidates can add neutral energy. Converted photons, neutral hadrons, secondary tracks and misidentified leptons can bias the mass or change the selected channel. Stored-electron PID is also a separate prescription from the main dielectron channel's [track–ECAL electron finder](../../production/macros/ElectronFinder.C).

## What the low-deposit tag actually does on τ daughters

The [truth-link audit](muon_pid.py) evaluated 10,000 events per optics setting using reconstructed tracks uniquely associated to stable τ daughters and passing the track acceptance. With no extra momentum or η restriction, the low-deposit criterion tags 40–44% of those muons and 18–19% of those pions. The [full table](pilot/muon_pid.csv) gives tracking losses, denominators and event-clustered counting uncertainties. Truth links enter only after the PID decision.

| Beam setting | Tagged μ / matched accepted μ, p ≥ 3 GeV and −1.01 ≤ η ≤ 0 | Tagged π / matched accepted π, same region |
|---|---:|---:|
| 9×130 | 85 / 94 (90.4%) | 67 / 260 (25.8%) |
| 9×275 high acceptance | 68 / 76 (89.5%) | 61 / 183 (33.3%) |
| 9×275 high divergence | 70 / 77 (90.9%) | 53 / 181 (29.3%) |

The high-momentum barrel subset illustrates the tradeoff. The simple cuts retain most matched muons there and also admit roughly a quarter to a third of matched charged pions. The scan-point directions, response variables, denominators and event environment differ from Hurley's study. A similar muon efficiency alone cannot validate the working point. These per-track probabilities are conditional on signal simulation. An estimate of candidate purity in data also needs background rates and event selection.

## How to validate a working point

1. Use independent single μ±, π±, e± and K± samples reconstructed with the same geometry, PID tables and cluster matching. Compare true momentum, reconstructed momentum, signed η, charge, matched calorimeter regions, sharing and missing-hit fractions. Report both tracking × PID efficiency and PID conditional on a matched accepted track. Quote π→μ and e→π fake probabilities separately.
2. Compare the two energy ratios against a likelihood including shower width or layer-by-layer HCAL energy on a disjoint validation set. Define what happens when a track stops or a cluster is missing. Fix thresholds before checking performance on an independent ditau sample. Preserve sparsely populated bins as unavailable.
3. For data-driven closure, J/ψ→μ⁺μ⁻ offers a mass-tagged muon probe and K⁰S→π⁺π⁻ offers a displaced pion probe. Match or reweight their p, η and environment to the τ daughters and check prompt-track, material and isolation biases. For projected backgrounds, include exclusive pion production, electromagnetic lepton pairs and inclusive photoproduction/DIS with realistic rates. Two neutrinos or more in a ditau decay preclude transferring a direct dimuon mass-window rejection to these events.
