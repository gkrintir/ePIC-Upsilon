# Are hard events repeated within a source sample?

We searched all unordered pairs in the ten original HepMC runs per setting that correspond to the public catalogue. Each setting contains 1,000,000 entries and 499,999,500,000 unordered comparisons. The [aggregate receipt](pilot/gen_archive_duplicates.json) records the pair counts for both tests. Event numbers and momenta are not needed in the receipt.

| Original source | Production matches within a run | Production matches between runs | Matches also sharing the charge-ordered tau pair, within / between runs |
|---|---:|---:|---:|
| 9×130 | 0 | 0 | 0 / 0 |
| 9×275 high acceptance | 0 | 0 | 0 / 0 |
| 9×275 high divergence | 0 | 0 | 0 / 0 |

There are 49,999,500,000 possible within-run pairs and 450,000,000,000 possible between-run pairs in each row. The [independent comparison across optics](GEN_IDENTITY.md) found the same generated hard scattering in all 1,000,000 corresponding 9×275 entries. Use one 9×275 event count for estimates of generator statistics. These results constrain duplicate kinematics at the stated precision. They do not establish independent random seeds, validate the decay model or determine the uncertainty of branching-fraction reference values.

## What constitutes a match?

The production test uses the incoming electron and proton, the scattered electron and recoil proton at their respective beam end vertices, and the parent vector $V=p_{\tau^-}+p_{\tau^+}$. It compares all 15 upper-triangular entries of their symmetric matrix of Lorentz scalar products (GeV²). The second test adds both signed tau vectors and checks all 28 entries of the extended matrix. No decay daughter, event offset, file hash or coincidence of lab-frame directions is required. Overall rotations, boosts and reflections leave the products unchanged, so counting equal products also admits mirror configurations.

Two entries match if every tested product agrees to $10^{-7}$ GeV² in absolute value. Sorting on the beam-proton–scattered-electron product allows an exhaustive search across the tolerance interval. This avoids splitting a matching pair across a rounding-bin boundary. Synthetic tests cover global reflection, replacement of a tau decay orientation at fixed pair momentum, interleaved run labels, boundary cases, and agreement with direct enumeration.

With the original inputs staged locally, run

```bash
python -m extensions.ditau.gen_archive_duplicates \
  --beam130 /path/to/130/source --hiacc /path/to/275a/source \
  --hidiv /path/to/275d/source --out work/ditau/gen_archive_duplicates.json
```
