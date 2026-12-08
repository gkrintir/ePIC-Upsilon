# Which τ methods apply to exclusive Υ production at ePIC?

A useful starting point is an opposite-charge pair of visible decay systems, with an explicit category for each lepton or hadron combination. The intact proton and scattered electron provide independent measurements when they are tagged. Two features of these particular inputs change which published methods are viable. The parent τ leptons are soft in transverse momentum, and the [original generator files](GEN_GUIDE.md) place τ production and decay at the same coordinates.

## Check of the actual vertex records

We inspected chunk 0000 of each of the ten runs per optics setting. Each column covers 10,000 events. The two 9 × 275 configurations represent different detector optics applied to corresponding generator samples and must remain separate.

| Input check | 9 × 130 | 9 × 275 high acceptance | 9 × 275 high divergence |
|---|---:|---:|---:|
| Generated τ leptons with daughters | 20,000 | 20,000 | 20,000 |
| Generated τ leptons with pT ≥ 10 GeV | 0 | 0 | 0 |
| Generated τ leptons with a displaced endpoint | 0 | 0 | 0 |
| Generated τ leptons with any displaced direct daughter's production point | 0 | 0 | 0 |
| True hadronic legs with three stable charged prongs | 3,091 | 3,122 | 3,122 |
| Of those legs, visible pT ≥ 5 GeV | 0 | 1 | 1 |
| Events with at least one true three-prong hadronic leg | 2,879 | 2,915 | 2,915 |
| Events with a stored AMVF primary vertex | 5,831 | 5,930 | 6,524 |
| Stored AMVF secondary vertices with two charged links | 17,911 | 18,475 | 18,453 |
| Stored helix secondary vertices with two charged links | 1,244 | 1,546 | 1,677 |
| Stored secondary vertices with three or more charged links, either collection | 0 | 0 | 0 |

The displacement check compares the EDM4hep coordinates of each status-2 τ with its endpoint and with the production coordinates of **every direct generator daughter**. The tolerance of 10⁻⁸ mm checks the stored record. It has no relation to the detector resolution. The full set of stored secondary vertices in these two collections had links to exactly two distinct, in-range, charged objects in `ReconstructedParticles`. A two-track vertex in the event cannot establish that three τ prongs came from a common vertex. A track impact parameter can also reflect the beam spot, detector resolution or a downstream hadron decay.

**Consequence for this analysis.** Requiring displaced tracks or training on their displacement would probe an unphysical signal lifetime in this production. Keep prompt-compatible prong reconstruction available for all six channels. For a lifetime study, produce an independent sample with the proper τ lifetime and boosted decay positions propagated into Geant, then repeat the endpoint/daughter check. Establish primary-vertex coverage, resolve three *distinct* candidate tracks, refit a common secondary vertex with track covariances, and measure signed transverse flight significance relative to the primary vertex. Determine vertex efficiency and fake rates separately versus pT, η and prong count. The current signal can test input plumbing and combinatorics only for this purpose.

## Lessons from existing studies

| Primary source | What carries over | What changes at ePIC |
|---|---|---|
| [Bardh Quni, ePIC EW/BSM, January 2026, slides 13–16](https://indico.bnl.gov/event/30532/contributions/118840/attachments/67685/116302/ePIC_BSMEW_Jan2026_v2.pdf#page=13) and [November 2026 update](https://indico.bnl.gov/event/35469/contributions/133257/attachments/74244/126953/CLFV_LQs_QUNI.pdf) | The 18 × 275 GeV leptoquark study tests a three-pion vertex, nearby activity and a hadronic visible mass. Charge sum and three-track mass are useful comparisons now. A fit using finite background simulation statistics could later support channel optimization. | The DIS process produces a hard τ and a hadronic recoil. Here the recoil is an intact proton and there are two τ decays. A cut on away-side hadronic energy, missing pT, flight distance or the published BDT score has no calibrated meaning in these samples. |
| [Ming Xiong Liu, sPHENIX pp → Υ → ττ benchmark, slides 20–24](https://indico.bnl.gov/event/30532/contributions/118840/attachments/67685/116302/ePIC_BSMEW_Jan2026_v2.pdf#page=20) | The parent and decay match this analysis. The study separates QCD, charm and bottom, and shows why constituent multiplicity should include single-particle candidates. Its bidirectional LSTM is a model to test against a simple cut-based baseline. | The talk labels its daughter-momentum jet study as generator level and identifies full detector resolution as a next step. Its pp background composition, classifier metrics and efficiencies do not predict performance for exclusive ep scattering. |
| [Ming Xiong Liu, high-pT ePIC BSM jet study, November 2026, slides 9–11 and 26](https://indico.bnl.gov/event/35469/contributions/133258/attachments/74237/126818/ePIC-BSM-Inclusive-presentations-1125-2026-Liu-v2.pdf#page=9) | Study visible mass, constituent charge, multiplicity and angular width. Split training and testing by independent generator file. Keep the corresponding high-acceptance and high-divergence generator events in the same split. | The study preselects truth τ pT ≥ 10 GeV and reconstructs jets above 5 GeV. The truth threshold alone removes every τ in our pilot. Apply charge conjugation to the positive leg. The other central system is a second τ with its own neutrinos, so it cannot calibrate the first τ momentum as a visible recoil jet. |
| [H1, τ production in ep, especially Tables 1–2](https://arxiv.org/abs/hep-ex/0604022) and [ZEUS, ep τ-pair production](https://arxiv.org/abs/1101.1390) | HERA studied elastic or quasi-elastic τ pairs using identified leptons and narrow hadronic candidates, with extra-activity and charge controls. H1's separate electron-pair, muon-pair, photoproduction and neutral-current DIS control samples give a practical starting point. ZEUS explicitly allowed a detected scattered electron. | HERA's two-photon τ continuum is an irreducible background to a resonance search here. Define vetoes outside identified τ legs and any electron/proton tags. Check exclusive direct Υ→ee/μμ responses in the same-flavour channels. Retune thresholds and determine control-region transfer factors in ePIC conditions. |
| [BABAR, lepton universality in Υ(1S) decays](https://arxiv.org/abs/1002.4358) | In Υ(3S) → ππΥ(1S), the measured dipion recoil tags the parent even when neutrinos escape. In double-tagged ep events the analogous estimator is the signed invariant mass squared of k + P − k′ − P′. Comparing recoil in Υ→ee and Υ→ττ is a useful detector closure test. | BABAR had a different initial state and a dipion transition. At ePIC both forward measurements, beam spread, radiation and unresolved extra activity affect the recoil. A visible ττ invariant mass or a single-tag recoil is insufficient to recover a narrow Υ peak. |
| [CMS, γγ → ττ in ultraperipheral PbPb collisions](https://cms-results.web.cern.ch/cms-results/public-results/publications/HIN-21-009/index.html) | CMS observed the μ + three-charged-hadron channel. Use the tracker charge sum, three-prong mass and visible-leg azimuthal opening angle to test this low-multiplicity topology. The angle can equivalently be expressed as acoplanarity, 1 − abs(Δφ)/π. | CMS had independent muon identification. Here a low calorimeter deposit is a hypothesis with pion contamination. Detector PID, cuts and rates all need separate validation. |

## Neutrinos and an interpretable comparison

The weak decay gives at least one neutrino per hadronic leg and two per leptonic leg. Additional generator-level decays can contribute neutrinos. Keep the full signed species counts and total invisible four-vector in closure plots. Several neutrinos generally have **nonzero combined invariant mass**. In a double-tagged event the missing four-vector after subtracting the two visible legs is an estimate of their **sum**. It also contains any missed neutral energy, radiation or unaccounted tracks. It does not determine each neutrino's momentum.

A useful validation compares the detector missing vector against the generator neutrino sum, in each true decay channel, and measures the residual with and without photon dressing. For a future fit, generate continuum γγ → ττ, direct dileptons and diffractive hadronic backgrounds under the same beam conditions. Use an independent generator file split to compare a simple visible-mass and recoil selection with a multivariate model. Check that input features such as activity, prongs and charge retain their performance on the independent files before tuning anything against a signal-region yield.

## Reproduce the vertex and pT checks

The [per-sample records](pilot/vertex_inputs/) include file URLs, input SHA-256, selection counts and validated associations. Run from the repository root. Use `--stage` for HTTPS access or replace it with `--cache /path/to/cached/files` to read the same files locally.

```bash
for sample in exclusive-Upsilon1S-Ditau exclusive-Upsilon1S-hiacc-Ditau exclusive-Upsilon1S-hidiv-Ditau; do
    base="work/ditau-methods/${sample}"
    python -m extensions.ditau.samples --sample "$sample" --protocol https --stride 100 --output "${base}.selection.json"
    python -m extensions.ditau.vertex_inputs --selection "${base}.selection.json" --stage --out "${base}.vertices.json"
done
```
