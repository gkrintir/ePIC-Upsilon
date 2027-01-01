# Which Υ(1S) → ττ measurements do these generated events support?

We checked the original **afterburned HepMC3**, before detector transport, then paired individual events with the generator record in the ePIC detector files. All checks here precede PID, proton tagging, event selection and candidate fitting. The [reconstruction pilot](pilot/README.md) uses 30,000 detector entries. It is a separate measurement.

| Evidence | Scope | What the comparison tests |
| --- | --- | --- |
| [Original ditau generator files](GEN_ARCHIVE.md) | Runs 0–9, 100,000 events per run in each of three settings | Both signed τ decays, source vertices and four-momenta, full stable final state, beams, phase space and decay mixture for the inputs to all 3,000 published detector files |
| [Original source against EDM](GEN_SOURCE.md) | 60,000 event pairs, two blocks from each run and setting | Exact input filename, simulation offset, event number, particles, parentage, momenta, vertices and time across the simulation boundary |
| [Direct Υ → ee control](GEN_SOURCE.md#independent-direct-ee-source-control) | Original run 0, 100,000 event pairs per setting | Initial beams, scattered electron, recoil proton and central four-vector shared by the ditau and dielectron production |
| [Detector-file GEN distributions](GEN_VALIDATION.md) | The same 60,000 unselected EDM entries, including 30,000 outside the reconstruction pilot | Independent decay labels, daughters and neutrinos, pair mass, visible mass, rest-frame spectra, primary and stable four-vector closure and βγ-dependent lifetime expectation |
| [Reused events and frames](GEN_IDENTITY.md) | Full pre-detector source and 60 detector files | Paired optics, [within-setting duplicate search](GEN_DUPLICATES.md), and invariance under the stored head-on transformation |
| [Neutrinos and missing four-momentum](GEN_FLOW.md) | 60,000 detector-file GEN entries | Compare all stable neutrinos to the missing four-vector formed from the initial ep system and all stable visible particles, including the forward tags |
| [Hadronic modes](GEN_HADRONS.md) and [pion spin analysis](GEN_SPIN.md) | Original generator records before detector acceptance | Compare π/K/π⁰ and exclusive three-pion modes to PDG values, then test angular correlations in πν × πν decays |
| [Two exceptional neutral-kaon cascades](GEN_CASCADES.md) | Every flagged stable τ decay in those 60 files | Resolve the parent momentum at production and at its endpoint and trace the difference back to the original event |

## Findings for analysis use

**Three-prong τ decays are usable as a prompt topology. A displaced three-prong efficiency cannot be measured in this production.** All **6,000,000** generated τ records have linked production and decay vertices with the same space-time coordinates. The primary interaction position varies event by event. This rules out a fixed global origin or the choice of reconstruction collection as an explanation for the missing lifetime. In the 60,000 matched events, the expected mean lab flight, averaged over the generated boost distribution, is 0.322 mm at 9×130 and 0.458 mm at 9×275. Retain the prompt charge, mass and prong categories in all six channels, including three-prong hadronic decays.

**For a displaced analysis**, generate events with a physical τ proper-time distribution and carry the same sampled displacement coherently through all daughters before detector simulation. For each τ check the signed longitudinal lab flight, transverse pointing residual, proper time and daughter birthplace against its momentum and the parent endpoint. Check charge, one-/three-prong modes and boosts separately, and verify that the source and detector-input vertex records agree event by event. Then calibrate the reconstructed secondary-vertex efficiency, resolution and fake rate versus flight, prongs and track kinematics. Smearing the existing truth vertex after hit simulation cannot supply the displaced tracks required by that measurement.

**Hard-scattering kinematics are consistent with the dielectron control for the checked events.** The τ-pair mass median is 9.46030 GeV in each detector-file subset. The absence of an explicit PDG 553 particle in the source requires a signal-specific interpretation of the common γ*p production vertex. The electron-method W starts above 19 GeV in this production. It does not cover the Υp threshold near 10.40 GeV. Q² reaches about 1 GeV² despite the directory name. Determine fiducial phase space from the event kinematics and verified generation configuration. The source does not establish the integrated production cross section, absolute event weights or the generator configuration for τ spin.

**Use these optics as alternatives.** The 9×275 high-acceptance and high-divergence simulations share hard events. Their detector efficiencies and migrations can be compared on paired events. Their statistical exposures cannot be added. The [source identity check](GEN_IDENTITY.md) establishes reuse across all one million aligned 9×275 source pairs. In the run-0 ee control, the distribution of the negative daughter relative to the virtual photon in the pair rest frame differs. The mean cos²θ* is about 0.333 in ττ and 0.396–0.397 in ee. Matching the ep and central-system four-vectors does not transfer the dielectron acceptance to ττ.

## Full-production branching comparison

The 20,000-event EDM subset per setting is statistically compatible with the six fixed-reference expectations. **The full source samples resolve a different mixture.** Each row below uses one million generated pairs. Per-branch uncertainties are MC statistical errors with both legs of an event kept together. The reference is the [2026 PDG τ listing](https://pdg.lbl.gov/2026/listings/rpp2026-list-tau.pdf#page=6), B(e) = 17.85 ± 0.04%, B(μ) = 17.37 ± 0.04%, B(h) = 64.78% by difference.

| Setting | B(e) (%) | B(μ) (%) | B(h) (%) | Six-channel χ² / ndf, fixed PDG | χ² / ndf, fitted fractions |
| --- | ---: | ---: | ---: | ---: | ---: |
| 9×130 | 17.7108 ± 0.0270 | 17.2525 ± 0.0268 | 65.0367 ± 0.0338 | 72.96 / 5 | 14.97 / 3 |
| 9×275 high acceptance | 17.6482 ± 0.0270 | 17.2765 ± 0.0268 | 65.0753 ± 0.0338 | 102.71 / 5 | 20.11 / 3 |
| 9×275 high divergence | 17.6482 ± 0.0270 | 17.2765 ± 0.0268 | 65.0753 ± 0.0338 | 102.71 / 5 | 20.11 / 3 |

The first test uses fixed PDG central fractions in all six channels and assumes independent signed decay choices. The second uses the single-leg fractions estimated from the source. Its p-values are 0.00184 at 9×130 and 0.000161 at 9×275. Even the fitted product of single-leg probabilities does not reproduce every pair count to MC statistical precision. The fixed-reference p-value cannot be interpreted as the significance of disagreement with world data. Including each PDG uncertainty separately gives e and μ deviations of −2.88 and −2.44 standard deviations at 9×130, and −4.18 and −1.94 at 9×275. These deviations are correlated. The tests assume statistically independent pair draws within a setting. The [full-source duplicate search](GEN_DUPLICATES.md) found no repeated hard configurations within any single setting. This cannot establish independence of the generator random-number streams. See the [raw counts](GEN_ARCHIVE.md#inclusive-channel-census) and [full numerical comparison](gen_validation/branching.json).

The [hadronic study](GEN_HADRONS.md) resolves an excess in the exclusive three-charged-pion channel after excluding neutral-kaon and ω feed-down. Its fraction of all τ decays is 9.298 ± 0.021% at 9×130 and 9.274 ± 0.021% at 9×275. The PDG reference is 8.99 ± 0.05%. The generator categories and photon convention are explicit. A reconstructed three-track candidate can also have a different decay history.

For efficiencies, divide the correct or selected signal counts by the generated count of the same true channel. For an eventual physical projection, apply the chosen physical true-channel mixture to the full migration matrix, with uncertainties. Do not apply branching fractions twice. A change to a τ decay model or angular distribution can change the efficiency within a true channel.

**Momentum and spin checks probe different physics.** In the original source records, every direct τ decay conserved its four-momentum within 4.3 × 10⁻¹⁴ GeV per component. The full-event ep residual exceeds 1 MeV in 1, 4 and 4 records per setting. The [archive audit](GEN_ARCHIVE.md) traces these residuals to production. The [pion polarimeter](GEN_SPIN.md) independently measures a positive correlation of the two charged-pion directions in the parent τ rest frames. In πν × πν decays the measured mean product is 0.0965 ± 0.0030 at 9×130 and 0.0867 ± 0.0030 at 9×275. Both strongly reject an uncorrelated-pair control. This supports keeping spin-sensitive observables in further studies. It does not identify the decay software, certify all angular distributions or remove the need to propagate model uncertainty to acceptance.

## Reproduce the validation

Install the [extension requirements](requirements.txt) from the repository root. This reproduces the 60-file study using the public read-only detector catalogue. The selection takes chunks 0000 and 0050 from each of the ten runs. Use a new output directory for each run.

```bash
set -e
d=work/ditau-gen
mkdir -p "$d/lists"
for sample in exclusive-Upsilon1S-Ditau exclusive-Upsilon1S-hiacc-Ditau exclusive-Upsilon1S-hidiv-Ditau; do
  python -m extensions.ditau.samples --sample "$sample" --protocol https --stride 50 \
    --output "$d/lists/$sample.json"
done
python -m extensions.ditau.gen_validate --selection "$d"/lists/*.json \
  --stage --jobs 3 --out "$d/edm"
```

Replace `--stage` with `--cache /path/to/edm` for locally staged files. To regenerate the tables and plots without downloading any event data, use the checked-in audit.

```bash
python -m extensions.ditau.gen_validate \
  --render-audit extensions/ditau/gen_validation/audit.json.gz --out work/ditau-gen/render
python -m extensions.ditau.gen_overview extensions/ditau/gen_validation/archive_9x*.json \
  --out work/ditau-gen/branching.json
python -m pytest -q tests/test_ditau_gen_*.py
```

The [archive inventory](GEN_ARCHIVE.md) describes the original inputs, the verified archive digests and their relation to the public production catalogue. The [source comparison](GEN_SOURCE.md#reproduction) gives the direct-ee control URLs and pairing commands. Original ditau generator inputs are needed to repeat that part. The public detector catalogue alone suffices for the independent EDM audit.
