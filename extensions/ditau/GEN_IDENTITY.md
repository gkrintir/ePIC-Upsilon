# Checking generator ancestry, frames and reused events

Run the audit from the repository root after staging the audit subset from the catalogue. The reader checks the input sizes and publishes aggregate comparison counts and extrema by optics.

```bash
python -m extensions.ditau.gen_identity --cache /path/to/cache \
  --jobs 3 --out work/ditau/gen_identity.json
```

## Independent input path

`gen_reader.py` consumes only PODIO metadata, generator particles, generator relations, and the optional event header. For each event, it excludes entries with generator status zero or the EDM4hep simulator-created bit set. It reconstructs ancestry from the **daughter** object IDs and independently compares the resulting directed graph to the parent IDs. Foreign collection IDs, invalid references, duplicate edges, cycles and nonreciprocal links fail the check. Removed simulation daughters of particles marked stable by the generator do not count as generated tau decay products.

Units come from the EDM4hep schema embedded in these input files. The production vertex and endpoint are three-vectors in millimetres. Time is creation time relative to the event in nanoseconds. The data model has no independent endpoint-time member. An endpoint from the simulated transport of a stable daughter must not be interpreted as the generator's tau decay position.

The audit reads both `MCParticles` and `MCParticlesHeadOnFrameNoBeamFX` as separate PODIO graphs with separate collection IDs. It resolves incoming beams, scattered beam electron and proton, and both tau signs by status, PDG code and parentage in each frame. The [EICrecon UndoAfterBurner implementation](https://github.com/eic/EICrecon/blob/23ce21ab520021df3763e004b6828a70be8bbb29/src/algorithms/reco/UndoAfterBurner.cc#L105-L202) changes the momentum through boosts and rotations, copies the spacetime fields and relinks the retained generator particles. Thus this comparison tests invariance within a derived copy of the same simulated event. It cannot validate the original HepMC before any beam effects.

## Comparing phase space within and across optics

The hard-scattering signature uses $W^2$, $Q^2$, $t$, $s$, $m_{\tau\tau}$, and the scalar product of the incoming electron with the negative tau. Adding the charge-resolved scalar products of that electron with each visible tau system, the visible-pair mass squared, and a hash of the sorted PDG/status/immediate-parent-species pattern checks for differences in subsequent decays. The hash is invariant to particle array ordering. Each visible system includes all stable non-neutrino descendants of its tau.

The audit searches across runs and chunks. A pair agrees only when **every** selected invariant differs by at most $10^{-7}$ in its stated units. A sorted $W^2$ range search checks neighbours across bin boundaries. Matching production kinematics and topology supplies evidence of event reuse. It cannot recover the random-number seed or prove complete four-vector identity. Counts are per unordered pair within a sample and per cross-pair between samples.

The [machine-readable summary](pilot/gen_identity.json) gives per-optics totals and maximum frame differences, plus the counts for each comparison.

## Results for 60 files

There were 20,000 checked entries in each optics sample. All 60,000 exposed both frames and passed the generator-graph and frame checks. The lab reader removed 55,777,693 simulator rows before constructing the generator graphs. Every event header contained scalar weight zero and an empty weight vector. These entries provide no event-weight normalization. The largest absolute lab-to-head-on difference was $1.94\times10^{-13}$ GeV for $m_{\tau\tau}$, $7.11\times10^{-14}$ GeV² for $Q^2$, $1.61\times10^{-10}$ GeV² for $W^2$, and $9.10\times10^{-12}$ GeV² for $t$.

| Comparison | Matching hard signatures | Matching signatures including decay products |
|---|---:|---:|
| Within any one optics sample, including different runs and chunks | 0 | 0 |
| 9×130 against either 9×275 optics | 0 | 0 |
| 9×275 high acceptance against high divergence | 20,000 | 19,998 |

The two 9×275 configurations agree in all 20,000 hard-scattering comparisons and in all topology fingerprints. Two detector realizations have different visible momenta from secondary neutral-kaon decays. The checked files thus contain 40,000 distinct tested **hard-scattering signatures** across 60,000 detector realizations. The two 9×275 optics should be compared as paired simulations. This test covers 60 of 3,000 files.

## Pairing the entire original 9×275 production

The [source-level comparison](pilot/gen_archive_identity.json) uses the original afterburned HepMC3 trees **before detector simulation**, covering all ten production runs per optics. It checks one-to-one alignment, particle species, statuses, and decay graph structure before comparing kinematics. No detector collection enters this check. The published results contain aggregate counts only.

All **1,000,000 high-acceptance/high-divergence event pairs** agreed in particle identities and graph structure. Across **15,774,269 corresponding particles per optics**, the signed mass squared and the four scalar products with the beam electron, beam proton, τ⁻ and τ⁺ agreed within $1.46\times10^{-10}$ GeV². This verifies common hard and decay kinematics under the beam transformations in these files. The two $K_S^0$ daughter discrepancies observed in the public detector-file subset are absent before detector simulation. In particular, the optics yield two realizations of one million source events at this beam energy. Counting two million independent physics events would overstate the statistical information.

With the two sets of original inputs staged locally, run

```bash
python -m extensions.ditau.gen_archive_identity --hiacc /path/to/275a/source \
    --hidiv /path/to/275d/source --jobs 3 --out work/ditau/gen_archive_identity.json
```
