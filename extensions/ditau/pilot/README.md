# Υ(1S) → ττ pilot

We processed 30 reconstructed ePIC files drawn from the upstream [SLIGHT catalogue](../INPUTS.md). Each beam and optics setting contributes ten files and 10,000 unweighted generated events. We replayed the same files with two PID choices. The 60,000 analysis rows describe 30,000 simulated detector entries. The same 10,000 generated events appear in both 9×275 optics. The two detector responses must be evaluated separately.

**[Channel counts and efficiencies](comparison.md)** compares all six final states for each setting. **[Invisible-system comparison](invisible.md)** gives the reconstruction coverage and the accuracy of transverse imbalance on a common set of events. The [signed decay-pair table](truth_submodes.csv) retains hadronic prongs and neutral pions for all observed combinations. For example, `h3p1pi0` identifies a hadronic leg with three charged prongs and one generator π⁰. The table also counts stable charged pions and kaons separately for each leg. The neutral pion is a decay label. Its photons enter the visible four-vector once. The underlying [channel table](channels.csv) includes both inclusive and proton-tagged selections. The [input manifest](files.csv) gives the exact file URLs, byte sizes and SHA-256 digests.

The separate [generator validation](../GEN_GUIDE.md) checks all original input runs and follows a larger 60-file subset through to the detector records. Use that study for branching fractions, phase-space coverage and τ flight.

### What this pilot establishes

- The stored charged-particle collection has no muon PID assignments in these files. True muonic tau decays are present at all three settings. Their daughters often enter other reconstructed channels or fail selection.
- With the exploratory low-deposit muon hypothesis, every setting populates all six reconstructed channels. At 9×130, 119 of the 642 true eμ decays enter the correct channel. Of the 441 reconstructed eμ candidates, 119 come from true eμ. That difference matters when considering backgrounds or combining channels.
- The low-deposit hypothesis changes hadronic assignments on the same events. At 9×130 the correct-channel hh efficiency falls from 30.0% to 17.1%. The migration matrix below shows where candidates went. These signal-only tests do not establish a calibrated tau or muon ID. The [track-level muon and pion study](../MUON_VALIDATION.md) measures identification and misidentification rates within the simulated signal events.
- Tagged electron and proton measurements give an independent check on the visible decay reconstruction. Subtracting the measured e′ and p′ from the incoming ep system estimates the mass squared of the full central system. Additionally subtracting the two reconstructed visible legs estimates the total missing four-vector. There is no unique separation of the neutrinos on an event-by-event basis.

![Truth to reco migration in the 9×130 low-deposit pilot](9x130-low-deposit-migration.png)

![Tagged kinematics and visible mass response in the 9×130 low-deposit pilot](9x130-low-deposit-kinematics.png)

![Invisible system in the 9×130 low-deposit pilot](9x130-low-deposit-invisible.png)

### Inspect the results without downloading events

Each `*.json.gz` contains the complete per-run report and the producer's original summary, including exact file checksums, cuts, software versions, producer and report source hashes. Histograms include underflow, overflow and missing-data counters. Inputs are uniformly counted. No absolute cross section or yield has been assigned.

From the repository root, regenerate the plots and channel table for any one of the six runs. This takes the saved bin counts as input.

```bash
python -m pip install -r extensions/ditau/requirements.txt
python -m extensions.ditau.pilot.bundle render \
  --name exclusive-Upsilon1S-Ditau-low-deposit \
  --out work/ditau/saved-9x130-low-deposit
(cd extensions/ditau/pilot && sha256sum -c SHA256SUMS)
```

### Reproduce the pilot from ROOT inputs

Run these commands from the repository root in Bash. From each exact catalogue entry, `--stride 100` selects chunk zero from each of the ten generator runs. Both PID profiles use the default track, prong and photon choices. The runner stages and verifies one whole HTTPS file per worker at a time. This replay downloads each input twice. A pre-populated directory with the exact file basenames can be supplied using `--cache /path/to/files` in place of `--stage` for both passes.

```bash
set -e
out=work/ditau/pilot-replay
mkdir -p "$out"
for sample in exclusive-Upsilon1S-Ditau exclusive-Upsilon1S-hiacc-Ditau exclusive-Upsilon1S-hidiv-Ditau; do
  python -m extensions.ditau.samples --sample "$sample" --protocol https \
    --offset 0 --stride 100 --output "$out/$sample.json"
  for pid in stored low-deposit; do
    run="$out/$sample-$pid"
    python -m extensions.ditau.run --selection "$out/$sample.json" \
      --pid-profile "$pid" --stage --jobs 2 --out "$run"
    python -m extensions.ditau.report --run "$run" --out "$run-report"
  done
done
python -m extensions.ditau.pilot.bundle freeze --runs "$out" --out "$out/snapshot"
```

The per-event output is left in the replay directory. Compare counts, bin contents, availability counters and input hashes with the saved snapshot. PNG byte hashes can depend on the installed Matplotlib version and fonts. For selection changes, see the separate [paired variation study](../VARIATIONS.md).
