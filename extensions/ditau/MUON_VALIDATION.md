# Track-level muon efficiency and charged-pion misidentification

How often does the low-calorimeter-deposit hypothesis tag a generated muon, and how often does it tag a pion? We checked the ten-run pilot in each optics setting, selecting all generator-stable μ± and π± descendants of the two signal τ leptons. There is no ditau pair-selection requirement in this test. It evaluates charged-track identification before event selection.

| Beam and optics | Tagged μ / accepted μ | Tagged π / accepted π | Tagged μ / all generated μ | Tagged π / all generated π |
| --- | ---: | ---: | ---: | ---: |
| 9 × 130 ep | 1,080 / 2,730 (39.6 ± 0.9%) | 2,592 / 13,490 (19.2 ± 0.3%) | 1,080 / 3,504 (30.8%) | 2,592 / 18,665 (13.9%) |
| 9 × 275 high acceptance | 1,216 / 2,753 (44.2 ± 1.0%) | 2,507 / 13,503 (18.6 ± 0.3%) | 1,216 / 3,468 (35.1%) | 2,507 / 18,619 (13.5%) |
| 9 × 275 high divergence | 1,198 / 2,728 (43.9 ± 1.0%) | 2,458 / 13,423 (18.3 ± 0.3%) | 1,198 / 3,468 (34.5%) | 2,458 / 18,619 (13.2%) |

Among uniquely linked τ daughters tagged as muons, identified pions outnumber genuine muons in each setting. A count of reconstructed μ-like legs alone therefore overstates the recovery of genuine μ decays. The tag also has a strong momentum dependence. At 9 × 275 high acceptance, it tags 350 of 1,262 accepted muons with generated momentum between 1 and 3 GeV (27.7%), and 315 of 337 between 5 and 10 GeV (93.5%). Pion misidentification in the same two bins is 24.8% and 18.6%.

![Track-level muon efficiency and pion misidentification versus generated momentum and pseudorapidity](pilot/muon_pid.png)

The [count table](pilot/muon_pid.csv) includes each one-dimensional bin, the two-dimensional momentum–pseudorapidity bins with generated entries, a generated-fiducial denominator and the restricted comparison below. The plot shows bins with ≥20 accepted tracks. Intervals are lower-inclusive and upper-exclusive except where indicated. Acceptance uses reconstructed momentum, so resolution permits occasional migration across generated boundaries. The errors are Monte Carlo standard errors of count ratios, clustered by event to account for several daughters of one event. They exclude detector and PID systematic uncertainties. The two 9 × 275 rows contain paired optics simulations and should be compared separately.

## What enters each denominator

For each accepted signal decay tree, count each stable μ or charged π once. Use its original MCParticles ObjectID as the key to `ReconstructedChargedParticleLinks`. Require a positive-weight association to exactly one reconstructed charged particle, and require that the reconstruction has exactly one positive link in the entire MC collection. A second track, a competitor secondary particle or a duplicate positive link makes the assignment ambiguous. No maximum-weight or ΔR fallback is used. Foreign collection IDs and invalid indices cause the validation to stop.

An **accepted track** has a unique association, unit charge, reconstructed pT ≥ 0.15 GeV and |η| ≤ 3.5. Low-Q² tagger electrons are excluded. The numerator uses the same `calo.low_deposit` implementation as the event analysis. It takes only reconstructed quantities and the existing PID hypothesis. The association above supplies the comparison label afterward. Charge signs are combined. The headline all-generated rate retains particles outside this acceptance and all matching losses.

| Optics | Species | No positive link | Ambiguous link(s) | Unique, outside acceptance | Unique and accepted |
| --- | --- | ---: | ---: | ---: | ---: |
| 9 × 130 ep | μ | 493 | 258 | 23 | 2,730 |
| 9 × 130 ep | π | 3,896 | 1,170 | 109 | 13,490 |
| 9 × 275 high acceptance | μ | 453 | 229 | 33 | 2,753 |
| 9 × 275 high acceptance | π | 3,727 | 1,208 | 181 | 13,503 |
| 9 × 275 high divergence | μ | 456 | 253 | 31 | 2,728 |
| 9 × 275 high divergence | π | 3,695 | 1,299 | 202 | 13,423 |

No positive association can mean reconstruction loss or missing MC links. The [diagnostics](pilot/muon_pid.json) separately count unlinked and ambiguous reconstructed tracks among all species. All 30,000 events had classified τ decay trees. The stored charged PID supplied zero μ assignments throughout.

## Where the public single-particle study overlaps

The [Hurley single-particle study](https://indico.jlab.org/event/871/contributions/16019/attachments/12199/19314/Hurley_POETIC_CLFV_BSM.pdf#page=7) uses additional shower information. The [January 2026 update](https://indico.bnl.gov/event/30532/contributions/118840/attachments/67685/116302/ePIC_BSMEW_Jan2026_v2.pdf#page=3) samples six narrow barrel η points. To examine the available signal statistics, select generated total momentum p ≥ 3 GeV and −1.01 ≤ η ≤ 0, the angular envelope of those points. This continuous interval contains the natural τ-decay spectrum. It does not reproduce the single-particle scan, training, charge composition or likelihood.

| Optics | Tagged μ / accepted μ | Tagged π / accepted π |
| --- | ---: | ---: |
| 9 × 130 ep | 85 / 94 (90.4 ± 3.0%) | 67 / 260 (25.8 ± 2.7%) |
| 9 × 275 high acceptance | 68 / 76 (89.5 ± 3.5%) | 61 / 183 (33.3 ± 3.5%) |
| 9 × 275 high divergence | 70 / 77 (90.9 ± 3.3%) | 53 / 181 (29.3 ± 3.3%) |

The higher muon efficiency in this region comes with substantial pion misidentification. The [PID discussion](PARTICLE_ID.md) describes the differences between the published method and the calorimeter working point tested here.

## Reproduce

Run from the repository root in Bash after installing `extensions/ditau/requirements.txt`. Use the exact pilot basenames in a cache or replace `--cache /path/to/cache` with `--stage` to download the inputs.

```bash
set -e
dir=work/ditau/track-id
for sample in exclusive-Upsilon1S-{Ditau,hiacc-Ditau,hidiv-Ditau}; do
  python -m extensions.ditau.samples --sample "$sample" --stride 100 --protocol https \
    --output "$dir/$sample.json"
done
python -m extensions.ditau.muon_pid --selection "$dir"/exclusive-*.json \
  --cache /path/to/cache --jobs 2 --out "$dir/muon_pid.csv"
python -m extensions.ditau.plot_muon_pid "$dir/muon_pid.csv" "$dir/muon_pid.png"
```
