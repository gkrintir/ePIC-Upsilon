# Particle flow in Υ(1S) → ττ events

**Question.** Does replacing the neutral part of EFZero with the calorimeter remnants from ePIC’s regional PFAlpha candidates improve the measured transverse momentum imbalance in exclusive ditau events?

## What the files contain

EFZero supplies measured charged particles and track-unmatched ECAL neutral candidates. The [earlier EFZero study](pilot/invisible.md) compared missing momentum from all of those particles with a second estimate using only the selected visible τ legs. Both estimates used the scattered electron and recoil proton. That comparison also includes the effect of requiring a reconstructible τ pair.

The newer test below reads six regional PFAlpha collections from the **same detector files**. The upstream [charged candidate maker](https://github.com/eic/EICrecon/blob/23ce21ab520021df3763e004b6828a70be8bbb29/src/algorithms/particle_flow/ChargedCandidateMaker.cc) records track and matched-cluster links. The [neutral remnant combiner](https://github.com/eic/EICrecon/blob/23ce21ab520021df3763e004b6828a70be8bbb29/src/algorithms/particle_flow/CaloRemnantCombiner.cc) groups the ECAL and HCAL remnants left after [charged-track subtraction](https://github.com/eic/EICrecon/blob/23ce21ab520021df3763e004b6828a70be8bbb29/src/algorithms/particle_flow/TrackClusterSubtractor.cc). These stages retain the constituent relations. The regional candidates have no assigned species or usable four-momenta in the samples checked here. These files contain no global `ReconstructedParticlesAlpha`. The [follow-on EICrecon task for assigning particle kinematics](https://github.com/eic/EICrecon/issues/2130) was open on 8 December 2026. The pinned code describes the producer logic. The exact EICrecon build hash of the production was not independently established.

## Comparison on identical events

We require a unique low-Q² electron, a unique Roman-pot or off-momentum proton, and valid inputs for all estimators. There is no requirement to reconstruct the visible τ pair. Each calculation starts with the same nominal beam four-vectors (including the crossing angle), measured tags, tag-overlap veto and central charged tracks. The measured missing four-vector is the incoming ep four-vector minus the two tags and central visible four-vector. Only the neutral term changes.

| Neutral term | How its four-vector is formed |
| --- | --- |
| EFZero | Sum the stored four-vectors of unmatched ECAL neutral particles. |
| PFAlpha ECAL control | Replace the entire EFZero neutral sum with linked **ECAL remnants** from all three detector regions. |
| PFAlpha ECAL + HCAL | Make the same replacement using linked **ECAL and HCAL remnants**. |

For both PFAlpha variants, a remnant with measured energy $E$ and direction $\hat{r}$ from the nominal interaction point contributes $(E\hat{r},E)$ in the lab. This massless assignment is an analysis choice. It provides neither a neutral-particle identification nor a fitted energy response. Each remnant collection ID and index must be valid, and each remnant must occur exactly once. A distinct pair of clusters can still share underlying calorimeter hits. We keep those events and measure their influence separately. No EFZero neutral or regional charged candidate is added to the replacement sum, and no MC association enters the detector estimate.

The reference is the vector sum of **all stable neutrinos from both τ decays**. The primary metric is the event-averaged transverse vector error $\langle |\vec p_{T,\rm miss}-\sum_\nu \vec p_{T,\nu}|\rangle$. Smaller is better. This differs from the error on the *magnitudes* in the [earlier pilot](pilot/invisible.md). The [numerical results](pilot/pf_comparison.json) give both metrics, quantiles, paired changes, and the six truth channels separately.

## Results

**Keep EFZero as the baseline for this signal’s double-tagged missing-momentum estimate.** Using only ECAL remnants gave nearly the same mean error. Using ECAL and HCAL remnants with the massless assignment increased the error at every beam and optics setting.

| Setting | Double tags | EFZero (GeV) | PFAlpha ECAL (GeV) | PFAlpha ECAL + HCAL (GeV) | Paired change, ECAL + HCAL minus EFZero (GeV) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 9×130 | 1,777 | 1.046 | 1.054 | 1.271 | +0.225 ± 0.016 |
| 9×275 high acceptance | 2,406 | 1.005 | 1.007 | 1.209 | +0.204 ± 0.012 |
| 9×275 high divergence | 2,444 | 0.874 | 0.877 | 1.071 | +0.198 ± 0.012 |

Each row starts with 10,000 unweighted events. The table shows the mean transverse-vector error on the common double-tag sample, with one MC standard error on the paired change. No τ-leg PID or generator kinematics were used to decide which reconstructed particles contribute. Summing the seven remnant collections independently of the candidate links reproduced all nine means in the first sample to better than $10^{-6}$ GeV.

![Paired changes in transverse-vector error by generated ditau channel and optics](pilot/pf_comparison.png)

**Check on another 30 files.** Without changing the hypotheses or cuts, the [second sample](pilot/pf_comparison_holdout.json) gave 1,667, 2,300 and 2,327 double tags at 9×130, 9×275 high acceptance and 9×275 high divergence. The ECAL + HCAL changes were respectively **+0.233 ± 0.016, +0.197 ± 0.012 and +0.199 ± 0.012 GeV**.

**What drives the comparison?** Removing every first-sample double-tagged event in which distinct remnants shared any calorimeter hit left 1,753, 2,385 and 2,428 events. Their ECAL + HCAL changes remained +0.208, +0.198 and +0.186 GeV. Shared hits alone therefore do not account for the difference. Recoil and track uncertainties are common to the estimates. The result measures the net effect of this particular neutral-energy assignment without isolating the source of the mismodelling.

Only 19, 38 and 36 double-tagged events in the first sample contained a generator-stable $K_L^0$, neutron or antineutron among the τ daughters. This signal cannot calibrate neutral-hadron response. The result also supplies no test of an eventual PFAlpha particle energy or species estimator, individual-neutrino resolution, or ττ background discrimination.

## Reproduce from the public detector files

From the repository root, install the [ditau requirements](requirements.txt). Full local detector inputs can be passed with `--cache /path/to/public/reco-files` in place of `--stage`. No original HepMC files or EICrecon installation are required to read the stored products. Rerunning the upstream algorithms from simulated detector inputs is a separate task.

```bash
python -m extensions.ditau.pf_compare --stage --chunks 0 --jobs 3 \
  --out work/ditau/pf-comparison.json
python -m extensions.ditau.pf_compare --stage --chunks 50 --jobs 3 \
  --out work/ditau/pf-comparison-second.json
```

To redraw the channel figure offline from the published summary statistics, run

```bash
python -m extensions.ditau.plot_pf_compare extensions/ditau/pilot/pf_comparison.json \
  work/ditau/pf-comparison.png
```

The two commands select different 1,000-event blocks from each of ten runs per setting. Each sample of 30 files is evaluated separately. The high-acceptance and high-divergence 9×275 samples share generator events, so their statistical exposures must remain separate.
