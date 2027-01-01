# Sensitivity to visible-pair reconstruction choices

The [pilot table](variations_pilot.csv) covers the first catalogue file in each of the three optics settings, 1,000 events per file. It compares a reference selection and four one-at-a-time changes on the **same events**, separately for stored PID and the exploratory low-deposit muon hypothesis. It uses the inclusive category without a recoil-proton tag. The variations are diagnostic choices. Assigning systematic uncertainties would require independent calibration and control samples.

## Pilot results

Each cell counts **assigned candidates / candidates with the correct channel**. A correct channel means that the two flavour labels agree with the generated channel as an unordered pair. It does not require a geometric match of the two legs and does not establish background purity.

| Beam setting | PID profile | Baseline | Cone 0.4 | Track pT ≥ 0.25 GeV | One prong only | Photon dressing |
|---|---|---:|---:|---:|---:|---:|
| 9×130 | Stored | 306 / 201 | 292 / 189 | 307 / 199 | 282 / 181 | 306 / 201 |
| 9×275 high acceptance | Stored | 277 / 191 | 266 / 184 | 275 / 189 | 258 / 177 | 277 / 191 |
| 9×275 high divergence | Stored | 278 / 204 | 268 / 195 | 277 / 202 | 259 / 186 | 278 / 204 |
| 9×130 | Low deposit | 350 / 154 | 342 / 149 | 350 / 153 | 336 / 145 | 350 / 154 |
| 9×275 high acceptance | Low deposit | 336 / 171 | 332 / 170 | 335 / 170 | 329 / 168 | 336 / 171 |
| 9×275 high divergence | Low deposit | 345 / 181 | 339 / 177 | 346 / 181 | 334 / 173 | 345 / 181 |

Requiring one prong removed 20 correct channel assignments in the 9×130 stored-PID pilot. Raising the track threshold there gained 10 and lost 9 channel assignments, giving a net increase of one. Removing softer tracks can recover an event because the pair must account for all accepted central tracks. Photon dressing changed 27, 34 and 36 visible masses in the three stored-PID pilots while leaving the channel yields unchanged. The low-deposit profile assigned more candidates and fewer correct channels in all three pilots. Stored PID has no muon hypothesis in these inputs. Low calorimeter deposits can come from both muons and hadrons. Neither profile measures calibrated muon efficiency or a cross section. The two 9×275 samples represent alternative optics for the same beam energies. Keep their results separate.

## Definitions and reproduction

The reference uses the defaults in [reco.py](reco.py). The four changes shrink the multiprong cone from 0.6 to 0.4, raise the track threshold from 0.15 to 0.25 GeV, restrict the default 1/3/5 hadronic prongs to one, or add unmatched EFZero photon hypotheses (PDG 22 in `ReconstructedNeutralParticlesZero`) to the nearest hadronic leg within ΔR ≤ 0.3. In the table, `generated` counts each true channel, `assigned` counts each reconstructed channel including migrations, and `correct_channel` counts their intersection. Unresolved truth entries remain in the all-event total. Gains and losses count entries individually relative to the baseline in the same PID profile. Their difference gives the signed change. `mass_changed_in_common` counts events still assigned to that channel with a changed visible mass.

From the repository root, the following will reproduce all six groups of rows. Replace `--stage` with `--cache /path/to/files` when the RNTuples have already been downloaded under their original basenames.

```bash
mkdir -p work/ditau-variations
for sample in exclusive-Upsilon1S-Ditau exclusive-Upsilon1S-hiacc-Ditau exclusive-Upsilon1S-hidiv-Ditau; do
  d="work/ditau-variations/${sample}"
  python -m extensions.ditau.samples --sample "${sample}" --protocol https --limit 1 --output "${d}.selection.json"
  for profile in stored low-deposit; do
    python -m extensions.ditau.variations --selection "${d}.selection.json" --stage \
      --pid-profile "${profile}" --out "${d}.${profile}.json" --csv "${d}.${profile}.csv"
  done
done
```

The JSON includes file URLs, entry counts, cut parameters and SHA-256 digests for staged or cached inputs. These are the first-file digests used for the table.

| Beam setting | SHA-256 |
|---|---|
| 9×130 | `86bbe0f2a3545e46d2e608efc4c2240dff55104e4abe2fb26b6bffa83c6d1eac` |
| 9×275 high acceptance | `2cb652e84bf146cc4832a120cdc2fee3dd1ffd3bce745d1130e1606d2e0f0d1f` |
| 9×275 high divergence | `f12320379fede2149a75efff1bd73f9804fcbbbb0a05a6e516dd4f26baf7457b` |
