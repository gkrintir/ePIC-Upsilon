# Hadronic tau decays in the source generator record

This check uses every event in the ten original HepMC3 files for each of the three configurations, after the beam afterburner and **before detector simulation**. Each configuration has one million tau pairs. The denominator in the table is all two million tau decays per configuration, including leptonic decays. The high-acceptance and high-divergence samples share hard events and are shown separately.

| Generated decay, charge conjugates included | 9×130 (%) | 9×275 high acceptance (%) | 9×275 high divergence (%) | PDG 2026 fit (%) |
|---|---:|---:|---:|---:|
| πν | 10.832 ± 0.022 | 10.849 ± 0.022 | 10.849 ± 0.022 | 10.82 ± 0.05 |
| Kν | 0.692 ± 0.006 | 0.706 ± 0.006 | 0.706 ± 0.006 | 0.697 ± 0.010 |
| ππ⁰ν | 25.586 ± 0.031 | 25.606 ± 0.031 | 25.606 ± 0.031 | 25.49 ± 0.09 |
| π2π⁰ν, excluding K⁰ | 9.204 ± 0.020 | 9.229 ± 0.020 | 9.229 ± 0.020 | 9.26 ± 0.10 |
| π⁻π⁺π⁻ν and conjugate, excluding K⁰ and ω | **9.298 ± 0.021** | **9.274 ± 0.021** | **9.274 ± 0.021** | **8.99 ± 0.05** |

The references are the five corresponding constrained-fit branching fractions in [PDG 2026, review 58, Table 58.1](https://pdg.lbl.gov/2026/reviews/rpp2026-rev-tau-branching-fractions.pdf#page=4). Each quoted MC uncertainty is the standard error across events, with the per-event value equal to half the number of the two legs in that mode. This preserves any within-event correlation. This comparison tests the realized generator mixture against world-average measurements. In particular, the selected three-charged-pion mode is higher by **0.31 and 0.28 percentage points** at 9×130 and 9×275. This difference is already present in the source, before reconstruction or PID. The archived inputs examined here do not supply a verified tune or decay-table explanation. The five benchmark values and uncertainties are unchanged from the [2025 edition](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-tau-branching-fractions.pdf#page=4).

## Decay definition and contamination checks

- Follow signed HepMC3 particle–vertex links from each status-2 tau. Require exactly one tau-flavor neutrino of the expected sign and the stated signed hadron species. Indirect pion decays through resonances such as ρ are included. Charge-fold the tau-positive record to compare both charges. The [evidence](pilot/gen_hadrons_archive.json) retains separate counts for each charge.
- Count a π⁰ at its parent record, before γγ or Dalitz decay. A neutral kaon, charged kaon, η, or ω retains its identity at the counting boundary. Its subsequent daughters cannot imitate a prompt pion-only decay. Cases outside the five comparisons, including mixed strange modes, remain separate. A reconstructed three-track candidate can contain decays outside this three-pion generator category.
- The source variation that lets neutral kaons decay before counting adds **5,677 and 5,807** legs to the nominal three-charged-pion categories at 9×130 and 9×275. It also adds 2,573 and 2,617 to π2π⁰. The separate variation allowing η/ω decays changes none of the five categories in these files. The retained neutral-kaon veto therefore matters even in signal-only samples.
- The nominal count tolerates photons attached directly to the tau decay vertex. Photons from π⁰ decays are already represented by that π⁰. Other photons remain explicit. No generator-photon energy threshold or attempt at experimental FSR subtraction is imposed. Of the selected comparison modes, only ππ⁰ν had direct-photon entries, 3,514 at 9×130 and 3,331 at each 9×275 optics. Excluding these would change the fractions to **25.411% and 25.440%**. The comparison with PDG branching fractions does not assert identity with every experimental radiative prescription.

## Reproduction

With the original HepMC3 inputs described in the [source audit](GEN_SOURCE.md) staged locally, from the repository root run the following. The committed result contains only aggregate counts, grouped by beam and optics. For the independent [run-0 spot check](pilot/gen_hadrons.json), pass only the first file in each directory.

```bash
python -m extensions.ditau.gen_hadrons \
    --beam130 /path/to/130/source/*.hepmc3.tree.root \
    --hiacc /path/to/275a/source/*.hepmc3.tree.root \
    --hidiv /path/to/275d/source/*.hepmc3.tree.root \
    --out work/ditau/gen_hadrons_archive.json --jobs 3
```
