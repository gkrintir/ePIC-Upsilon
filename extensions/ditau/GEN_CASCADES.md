# Why do some stable-descendant sums miss the parent tau momentum?

Two of the 60,000 detector-file events in the generator audit exceed 0.1 MeV in at least one component of the parent τ four-momentum minus the sum over its stable descendants. Both primary τ decays conserve four-momentum within the tolerance. In both cases the largest discrepancy appears at a neutral-kaon decay downstream of the τ.

| Detector setting | Flagged events / events checked | Direct daughter species counts across flagged kaons | Maximum residual at kaon production (MeV) | Maximum residual at kaon decay (MeV) |
|---|---:|---|---:|---:|
| 9 × 130 | 0 / 20,000 | — | — | — |
| 9 × 275 high acceptance | 1 / 20,000 | 1 π⁺, 1 π⁻ | 60.95 | 0.00291 |
| 9 × 275 high divergence | 1 / 20,000 | 2 π⁰ | 78.48 | 0.01056 |

For each flagged kaon decay, the comparison uses the same direct daughters. The residual is the largest absolute difference in any component of the parent four-momentum and the sum of the daughter four-momenta. EDM records the endpoint three-momentum. The endpoint energy is calculated on shell using the stored kaon mass. The recorded kaon flight lengths span 503–2,394 mm.

In the two original afterburned HepMC decays checked, both source decay graphs matched and every component of the kaon decay residual was below 2 × 10⁻¹⁵ GeV. The [source validation](GEN_SOURCE.md) describes the pre-Geant production record. In the detector files the endpoint momenta account for the apparent imbalance to within 11 keV in every component. These measurements do not identify the microscopic process along the trajectory. Keep the events and preserve the residuals in the distributions. A mass peak made from the two parent τ momenta is insensitive to the downstream kaon change.

The [aggregate results](pilot/gen_cascades/endpoints.json) contain only counts and extrema by detector setting. Empty subsets have undefined extrema. Reproduce the report from the repository root with the generator audit and its inputs available locally. The public audit loads the detector files listed in its companion manifest and checks the total number of flagged events per optics. Without a file cache, use `--stage` to fetch those inputs.

```bash
python -m extensions.ditau.verify_gen_cascade \
  --audit work/ditau-gen/gen_validation/audit.json.gz \
  --aggregate-public --cache /path/to/detector/file/cache \
  --source-base /path/to/original/HepMC/files \
  --out work/ditau-gen/cascade-endpoints.json
```

The optional `--source-base` checks the original afterburned decays against the file metadata, particle identities and topology. Omitting it leaves the source comparison out of the report. Individual detector and source records require an explicit `--private-event-details` request for local investigation.
