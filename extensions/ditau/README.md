# Exclusive Υ(1S) → τ⁺τ⁻ at ePIC

This extension reads the SLIGHT detector simulations for $ep\to e'p'\Upsilon(1S)$ and follows both τ decays. It keeps **ee, eμ, μμ, eh, μh and hh**, including both charge assignments. Here h denotes a hadronic τ decay. The three beam and optics scenarios are analyzed separately. The existing Υ→ee producer, cuts, normalizations and paper outputs are unchanged.

Start with the [generator validation](GEN_GUIDE.md). It follows the original pre-detector events into the detector files, tests the six branching fractions and identifies which τ observables these inputs support.

The [pilot results](pilot/README.md) cover ten files per optics setting. They show how often the reconstruction finds the correct channel, where channels migrate and how much information the forward tags recover. They also show how often pions can enter a muon category. These are unweighted, signal-only results.

## From the input catalogue to a report

Run from the repository root using Python 3.11 or newer. A new environment needs only the extension dependencies for this workflow.

```bash
python -m pip install -r extensions/ditau/requirements.txt
python -m extensions.ditau.samples

d=work/ditau/9x130
python -m extensions.ditau.samples --sample exclusive-Upsilon1S-Ditau \
  --protocol https --limit 1 --output "$d/selection.json"
for profile in stored low-deposit; do
  python -m extensions.ditau.run --selection "$d/selection.json" \
    --pid-profile "$profile" --stage --out "$d/$profile"
  python -m extensions.ditau.report --run "$d/$profile" --out "$d/$profile-report"
done
```

Open `report.md` in each report directory. `channel_efficiencies.csv` gives raw numerators, denominators and Wilson intervals. `report.json` retains matrices, binned responses and their underflow, overflow and unavailable entries. Each `events.jsonl` row points to its original file and entry. The corresponding `summary.json` records the cut settings, beam optics, file counts, checksums and software versions. Failed reads abort the run so that unread files cannot become apparent inefficiencies.

The supplied [catalogue](INPUTS.md) is pinned to a commit of [the file-finding example](https://github.com/rahmans1/upsilon-analysis-example). Use `--stride 100` in place of `--limit 1` to select the first chunk in all ten runs, as in the pilot. Remove both flags for the entire 1,000-file sample. Substitute `exclusive-Upsilon1S-hiacc-Ditau` or `exclusive-Upsilon1S-hidiv-Ditau` and change the output directory for 9×275 GeV. Their generated events are paired in the pilot. Pooling them would double count exposure.

`--stage` downloads one complete HTTPS input to temporary disk per worker, verifies the catalogue byte count and records its SHA-256. With local inputs, use `--cache DIR` containing original basenames. Omit both to stream fields. HTTPS streaming requires the HTTP dependencies in this extension. For `root://`, install the XRootD client and `fsspec-xrootd` or use an eic-shell with working XRootD support.

## What is reconstructed

| Stage | Inputs and interpretation |
| --- | --- |
| Generator truth | Find an explicit 553→τ⁺τ⁻, or the checked common γ*–proton vertex in these named signal files. Follow each signed τ tree. Separate all stable visible daughters and neutrinos. Record stable species, charged prongs and explicit generator π⁰s within each leg. A π⁰ can label a submode while only its stable daughters enter the visible four-vector. Retain unclassified events in the denominator. |
| Two visible τ candidates | Partition reconstructed tracks into two disjoint legs with opposite total charge. Leptonic legs have one e or μ hypothesis. Hadronic legs accept one, three or five π/K hypotheses. Require a unique assignment. Remove identified low-Q² tagger electrons and account for a possible backward scattered electron or forward proton. Default thresholds and the exact cone and mass definitions are in [reco.py](reco.py). |
| Electron, pion and muon ID | The stored charged PID comes from the production's parameterized detector simulation. It can label electrons and charged hadrons, with no muon output in this production. The alternative `low-deposit` profile tests π/unknown tracks with a positive matched HCal deposit and low calorimeter E/p as muon hypotheses. Shared clusters are excluded. See the [public PID studies](PARTICLE_ID.md) and [matched μ/π response](MUON_VALIDATION.md). |
| Visible mass and neutral energy | The baseline uses charged legs. An optional variation dresses hadronic candidates with nearby unmatched EFZero electromagnetic deposits under a photon hypothesis. Truth visible mass includes all stable visible daughters. Their difference tests lost energy and assignment. Neutrinos broaden the distribution, so the Υ→ee mass window and Gaussian peak fit are inapplicable. |
| Electron and proton tags | Report selections inclusive of the recoil tag and separately requiring a reconstructed RP/OMD proton. Use the same generated denominator. With a unique backward tagger electron, compute electron-method W and Q². With a unique proton, compute \(\lvert t\rvert\) from its lab four-vector. Both tags give the signed squared recoil mass against e′p′ before any τ-leg subtraction. |
| Neutrinos and particle flow | The τ pair generally contributes two to four neutrinos. Compare their generator-level **sum** with the double-tagged missing four-vector, subtracting either both visible τ candidates or all measured EFZero particles. Missing hadrons, acceptance and resolution also enter the imbalance. Individual neutrino momenta remain undetermined. [EFZero definitions](PF.md) and [paired PFAlpha comparison](PF_ALPHA.md) |
| Validation | For each of the six channels, report all generated, any selected, correct channel, and the subset with both signed visible axes matched within ΔR < 0.3. Signal-only fractions in the migration matrix do not include continuum or instrumental backgrounds. See the [paired cut variations](VARIATIONS.md) and [assessment of published τ methods](TAU_METHODS.md). |

The generator filename contains `q2_0to0.01`, yet the checked records extend to nearly 1 GeV². The workflow imposes no phase-space cut based on that filename. The reconstruction is independent of the truth decay labels. Stored input PID is partly truth-assisted upstream, as described in [the production notes](INPUTS.md).

## Larger jobs and normalization

Use disjoint file ranges for batch jobs. Each range can use `--jobs N` for file-level parallelism. A merge checks sample, optics, selection, source and software fingerprints, file uniqueness and event-stream checksums. Merge before making a report. For example, the following processes four files in two shards.

```bash
d=work/ditau/shards
for first in 0 2; do
  python -m extensions.ditau.samples --sample exclusive-Upsilon1S-Ditau \
    --protocol https --offset "$first" --limit 2 --output "$d/s$first.json"
  python -m extensions.ditau.run --selection "$d/s$first.json" --stage \
    --jobs 2 --out "$d/run$first"
done
python -m extensions.ditau.merge "$d/run0" "$d/run2" --out "$d/combined"
python -m extensions.ditau.report --run "$d/combined" --out "$d/report"
```

An absolute yield requires a verified cross section for this generator phase space. The report can accept `--lumi-fb L --sigma-tautau-fb S --normalization-source SOURCE`. Here $S=\sigma(ep\to e'p'\Upsilon)\,\mathcal{B}(\Upsilon\to\tau\tau)$ in fb, **before** the individual τ decays. The selected yield per channel is $L S N_{\rm selected}/N_{\rm generated}$ and includes migrations. Do not multiply by τ branching fractions a second time. No absolute rate is assigned in the pilot. A sensitivity comparison still needs nonresonant γγ→ττ, direct dileptons migrating into the τ categories, hadronic backgrounds, and data-driven control samples for misidentification. A differential cross-section extraction also needs a verified flux, generator normalization and response validation.

Run `python -m pytest -q tests/test_ditau_*.py` for the extension checks. The repository-wide suite is `python tools/run_checks.py`.
