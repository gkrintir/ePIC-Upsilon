# Generator validation of exclusive Υ(1S) → τ⁺τ⁻

All counts refer to unweighted generator entries before detector acceptance or PID. Each optics setting is evaluated separately. The two 9×275 settings share generator inputs and cannot be added as independent statistics.

[Generator validation guide](GEN_GUIDE.md) · [Numerical audit](gen_validation/audit.json.gz) · [Input inventory](gen_validation/files.csv)

[Archive provenance](GEN_ARCHIVE.md) · [Pre-detector source audit](GEN_SOURCE.md) · [Optics identity audit](GEN_IDENTITY.md) · [Cascade exceptions](GEN_CASCADES.md)

## Parent and production kinematics

The pair mass uses the generated τ four-vectors. In signal records without a 553 particle it tests the mass of the common ττ system. A compatible mass alone cannot identify the production generator, distinguish signal from continuum or establish the resonance line shape. The [PDG Υ(1S) listing](https://pdg.lbl.gov/2025/listings/rpp2025-list-upsilon-1S.pdf) gives 9.46040 GeV as the nominal mass.

| Optics | Files / events | Median ττ mass (GeV) | 5–95% mass interval (GeV) | W range (GeV) | Q² range (GeV²) | Events Q² ≥ 0.01 GeV² | Median p* (GeV) |
|---|---|---|---|---|---|---|---|
| 9×130 GeV | 20 / 20,000 | 9.460300 | 9.460192 – 9.460409 | 19.271 – 68.423 | 4.65e-09 – 0.998 | 5,861 | 4.38375 |
| 9×275 GeV · high acceptance | 20 / 20,000 | 9.460300 | 9.460190 – 9.460407 | 19.390 – 99.494 | 4.47e-10 – 0.989 | 5,716 | 4.38375 |
| 9×275 GeV · high divergence | 20 / 20,000 | 9.460300 | 9.460190 – 9.460407 | 19.390 – 99.494 | 4.47e-10 – 0.989 | 5,716 | 4.38375 |

**Near-threshold coverage.** The lowest sampled W is 19.27 GeV. These entries do not validate acceptance near the physical Υp threshold of about 10.40 GeV.

![Generator pair mass, W and photon virtuality for each optics](gen_validation/kinematics.png)

W from the scattered electron is checked against the invariant mass of the recoil proton and ττ system. The expected common τ momentum in the pair rest frame follows the two-body mass relation. Consult the numerical residuals before inferring that a production vertex conserves four-momentum. The measured Q² tail above the nominal 0.01 GeV² appearing in a source path matters for normalization. Use a generated event's measured Q² for phase-space cuts and establish the integration range independently before quoting an absolute rate.

## Four-momentum conservation and decay vertices

For each tested vertex the residual is the largest absolute difference among its four-vector components. A τ-decay flag corresponds to a lab residual above 0.0001 GeV, an exclusive-production flag to more than 0.001 GeV. The production vertex uses the parent τ momenta. The full-event check replaces them with the complete stable daughter system. The τ figures count legs, the table counts events with at least one failure. The first log-x interval includes zero and values below 10⁻¹⁰ GeV.

| Optics | Direct τ decay flags | Stable τ decay flags | Production-vertex flags | Full stable-event flags | Max stable τ residual (GeV) | Max exclusive ep residual (GeV) |
|---|---|---|---|---|---|---|
| 9×130 GeV | 0 | 0 | 0 | 0 | 5.778e-06 | 0.0003608 |
| 9×275 GeV · high acceptance | 0 | 1 | 0 | 1 | 0.06095 | 0.0006662 |
| 9×275 GeV · high divergence | 0 | 1 | 0 | 1 | 0.07848 | 0.0006662 |

The table reports aggregate event counts and the largest residual per setting. The [cascade study](GEN_CASCADES.md) gives the aggregate outcome of the vertex checks. To trace a particular decay, rerun the [audit](GEN_GUIDE.md#reproduce-the-validation) on local copies of the original inputs. Check each τ, the production vertex and the complete cascade separately. Cancellation in a sum over an event can hide a failed decay vertex.

| Optics | Endpoints at exactly zero / measured τ legs | Max daughter flight (mm) | Mean expected lab flight (mm) | Mean stored proper cτ (mm) |
|---|---|---|---|---|
| 9×130 GeV | 40,000 / 40,000 | 0 | 0.3224 | 0 |
| 9×275 GeV · high acceptance | 40,000 / 40,000 | 0 | 0.4575 | 0 |
| 9×275 GeV · high divergence | 40,000 / 40,000 | 0 | 0.4575 | 0 |

**The generator records no τ flight in these inputs.** All measured endpoints coincide with their respective production points. A displacement or secondary-vertex efficiency extracted from these events would not describe physical τ decays.

The expected curve integrates an exponential decay-length law for *each generated τ*, with mean βγcτ from its lab momentum, stored mass and [cτ = 0.08703 mm](https://pdg.lbl.gov/2025/download/db2024.pdf#page=20). The curve is a physics reference. No vertex coordinates were smeared or replaced. Use lifetime-enabled generator inputs before testing displaced selections.

![Decay and exclusive-production closure residuals, and measured versus expected flight](gen_validation/closure_flight.png)

## Decay-mode composition

Entries give **observed / expected** for each unordered pair of generator decay labels. The expectations use the [PDG 2026 inclusive τ-decay fractions](https://pdg.lbl.gov/2026/listings/rpp2026-list-tau.pdf#page=6), with B(h) = 1 − B(e) − B(μ), equal charge-conjugate rates and independent choices of decay flavour. Radiative leptonic decays belong to e or μ.

| Optics | ee | eμ | μμ | eh | μh | hh | Six-channel χ² p |
|---|---|---|---|---|---|---|---|
| 9×130 GeV | 663 / 637.2 | 1,235 / 1,240.2 | 572 / 603.4 | 4,596 / 4,625.3 | 4,482 / 4,500.9 | 8,452 / 8,392.9 | 0.6414 |
| 9×275 GeV · high acceptance | 649 / 637.2 | 1,203 / 1,240.2 | 568 / 603.4 | 4,633 / 4,625.3 | 4,546 / 4,500.9 | 8,401 / 8,392.9 | 0.5658 |
| 9×275 GeV · high divergence | 649 / 637.2 | 1,203 / 1,240.2 | 568 / 603.4 | 4,633 / 4,625.3 | 4,546 / 4,500.9 | 8,401 / 8,392.9 | 0.5658 |

These comparisons use the sampled detector files and fixed reference central values. The [generator validation guide](GEN_GUIDE.md) compares the full generator population and independent control samples. An observed pair fraction counts each classified event once. The numerical output also tests charge exchange and dependence of the two flavour choices. Flavour agreement by itself leaves τ spin correlations unconstrained.

![Observed vs reference τ channels, and visible mass for each channel](gen_validation/decay_channels.png)

![Lepton energies and angles in the tau rest frame](gen_validation/leptonic.png)

The rest-frame energy variable is x = 2E*ℓ/mτ. The [tree-level, massless, angle-integrated V−A guide](https://pdg.lbl.gov/1998/taudec_s035225.pdf) has density 2x²(3−2x). A massive muon, photon radiation, the event-record treatment of decay copies and finite binning can change the observed shape. The two-dimensional plot uses events with two leptonic decays and reports the Pearson correlation of the two helicity angles’ cosines. The [pion polarimeter check](GEN_SPIN.md) tests a longitudinal spin correlation against unrelated pairs in the source events. A precision spin-model comparison also requires a documented generator polarization and decay model.

## Event record and scope

| Optics | Classified / processed | Explicit Υ records | Implicit γ*p vertex | Independent label mismatches | Lab / head-on particle-content mismatches |
|---|---|---|---|---|---|
| 9×130 GeV | 20,000 / 20,000 | 0 | 20000 | 0 | 0 |
| 9×275 GeV · high acceptance | 20,000 / 20,000 | 0 | 20000 | 0 | 0 |
| 9×275 GeV · high divergence | 20,000 / 20,000 | 0 | 20000 | 0 | 0 |

| Optics | Wrong primary ν content (events) | Additional or different stable ν content (events) | Zero scalar / empty vector weights |
|---|---|---|---|
| 9×130 GeV | 0 | 2 | 20,000 / 20,000 |
| 9×275 GeV · high acceptance | 0 | 2 | 20,000 / 20,000 |
| 9×275 GeV · high divergence | 0 | 2 | 20,000 / 20,000 |

In a leptonic decay the primary vertex contains two neutrinos, and in a hadronic decay it contains one. Secondary generator decays can add neutrinos to the stable final state. Keep all descendants when calculating missing four-momentum. The audit tabulates the distribution of signed neutrino species and multiplicities for each τ charge. Zero or absent event weights supply no absolute rate.

The [source audit](GEN_SOURCE.md) checks the records before detector simulation. The checks on this page inspect the generator particles embedded in the detector files. The inventory records the selected files and hashes. Neither the optical configurations nor repeated stored copies of the truth record provide independent physics replicas. The decay fractions, rest-frame shapes and conservation checks can test specific generator properties. They do not establish a production cross section or a validated τ spin model.
