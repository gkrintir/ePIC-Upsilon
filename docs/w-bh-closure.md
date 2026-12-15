# Does the 65–100 GeV Υ(1S) point survive a dielectron mass fit?

At 9 × 275 GeV and 2.5 fb⁻¹, the proton-tagged signal simulation gives **161.0 pb** in the highest true photon–proton energy bin. Adding Bethe–Heitler (BH) background and refitting gives **161.0 pb** when the input and fit share a continuum shape. Fitting a second, independent BH sample gives **31.8 pb**, with a fixed-shape statistical interval of **0–99.3 pb**. Both tests use the same injected Υ decays. The independent test fails to recover the original point.

![Dielectron mass fit to independent continuum pseudo-data and four high-W cross-section estimates](plots/w-bh-closure.png)

## Where the 161 pb comes from

In the held-out signal simulation, 21.417 reconstructed Υ(1S) decays pass the 9.3013–9.6193 GeV dielectron-mass window and have a reconstructed W between 65 and 100 GeV. Of these events, 0.537 migrate from lower true W. The probability for a fiducial high-W decay to be selected in this window and reconstructed in this W bin is 0.137063. The archived photon flux, branching fraction and luminosity convert each recovered fiducial decay to 1.056947 pb in this true W bin.

$$
\frac{21.417-0.537}{0.137063}\times 1.056947\ {\rm pb}=161.0\ {\rm pb}.
$$

The generator truth in the held-out sample gives 159.2 pb. The small difference from 161.0 pb comes from applying the original detector response and extraction. The 9.35–9.55 GeV window in the inclusive pilot uses a narrower mass interval and integrates over W. [Archived response and conversion factors](../analysis/data/bh_pilot/w_9x275-hiacc_1s_response.json)

## Adding a continuum under the peak

Each detector sample uses 20 public files per helicity, or 40,000 generated events. Files 0000–0019 calibrate the BH shape. Files 0020–0039 supply independent pseudo-data. Each sample uses the TFoam event weights and the separate beam-helicity conditional benchmark cross sections (25.59 and 28.95 pb), which average to 27.27 ± 1.21 pb before selection. The error on that generator rate covers numerical integration. Independent four-body QED integration (24.38 ± 0.08 pb, −10.6% relative to the unweighted 27.27 pb EpIC rate used here and −3.7% relative to the 25.32 ± 0.28 pb eight-seed inverse-variance EpIC mean), multi-seed Pauli antisymmetrization in the central dielectron acceptance (1.002× for Q² < 0.05 GeV², 1.022–1.028× at truth level for Q² < 1 GeV², and 1.000× through actual detector pair assignment for Q²_true ≤ 1 GeV²), and HERA measurements confirm the 1.0× same-species QED prescription while keeping this conditional EpIC normalization until the original pre-afterburner production log is archived. [Generator benchmark and QED/HERA validation](bh-generator-benchmark.md#first-principles-qed-and-hera-experimental-validation)

| Expected events inside the high reconstructed W bin and 1S mass window | Calibration sample | Independent sample |
|---|---:|---:|
| Υ(1S) | 21.42 | 21.42 |
| Υ(2S) + Υ(3S) | 0.19 | 0.19 |
| BH continuum | 134.05 ± 53.36 | 64.24 ± 17.58 |
| All candidates | 155.66 | 85.85 |
| Υ(1S) fraction | 13.8% | 24.9% |

The table quotes finite detector-simulation errors for BH. The additional generator-integration errors on those two yields are 7.76 and 2.63 events. The independent and calibration samples differ by 1.24 combined detector-simulation standard deviations. The high-W 1S window contains 38 BH simulation events in the independent sample and 56 in the calibration sample.

| Treatment of the 65–100 GeV point | Extracted σ(γp → Υ(1S)p) | Fixed-shape statistical interval |
|---|---:|---:|
| Original signal-only input | 161.0 pb | — |
| Count every pair in the independent sample’s 1S window as signal | 647.8 pb | — |
| Subtract the known simulated BH and excited-state leakage in all five W bins | 161.0 pb | — |
| Fit pseudo-data that share the calibrated BH shape | 161.0 pb | 81.3–246.4 pb |
| Fit independent BH pseudo-data using the calibrated shape | 31.8 pb | 0–99.3 pb |
| Exchange the roles of the two BH samples and repeat the fit | 527.5 pb | 437.0–623.3 pb |

With exact knowledge of the component yields, the independent high-W window gives 85.85 − 64.24 − 0.19 = 21.42 expected Υ(1S) events. Subtracting the known components in every reconstructed W bin recovers the original signal yield vector and its 161.0 pb point. The independent mass fit instead assigns 6.09 events to Υ(1S) across 8–12 GeV in the upper reconstructed W bin, or 5.41 inside the 1S window. Including migration from the other fitted bins then gives 31.8 pb.

ZEUS counted 159 dimuon candidates in its 60–130 GeV W bin. After normalizing the BH template to the mass sidebands, it extracted 41 ± 13 Υ events across three states and attributed 30 ± 9 to Υ(1S). The reported Υ(1S) cross section was 160 pb at W = 100 GeV. Both the ZEUS result and the original ePIC signal simulation can therefore yield about 160 pb even when the selected sample contains a substantial continuum. [ZEUS, Sec. 6 and Table 1](https://arxiv.org/abs/0903.4205)

## Fit and uncertainties

The binned Poisson likelihood uses 50 MeV dielectron-mass bins across 8–12 GeV and the five native reconstructed W bins with edges 20, 50, 55, 60, 65 and 100 GeV. Training events from the rematched signal tuples define the three mass shapes. Held-out signal events enter the pseudo-data. The fit varies five nonnegative true-bin Υ(1S) cross sections along with the independent Υ(2S), Υ(3S) and BH yields in each reconstructed W bin. The BH shape uses the weighted template smoothed independently in each W bin with a reflected Gaussian of width 0.10 GeV. Its normalization floats independently in each W bin.

For reconstructed W bin $r$, the expected Υ(1S) yield across the full fitted mass range is

$$
N^{1S}_r = \frac{\sum_t R_{rt}\,\sigma_t/c_t + F_r}{f_r}.
$$

Here $R_{rt}$ is the original narrow-window detector response, $c_t$ is the conversion in pb per fiducial decay in true W bin $t$, and $F_r$ is the feed-in yield in the narrow window. The training signal fraction $f_r$ inside the narrow window is measured event by event. Feed-in is zero for this calibration. The fit assumes that the training mass shape within each reconstructed W bin describes its mixture of true W. In the original signal tuples, zero held-out candidates outside the signal truth cuts enter the highest W bin and 1S mass window.

The quoted intervals profile the other 19 parameters at a rise of one unit in Poisson deviance. The mass shapes, response, luminosity, branching fraction and flux are fixed. Across 1,000 matched-shape Poisson pseudo-experiments injected at 160.99 pb, the 16th, 50th and 84th percentiles of the fitted point were 81.4, 163.3 and 240.0 pb. The interval covered the injection in 69.9 ± 1.5% of trials.

Resampling whole independent detector files within each helicity 300 times gives 16th, 50th and 84th percentiles of 0, 13 and 135 pb with the calibration template held fixed. Changing the BH smoothing width to 0.05 or 0.15 GeV gives 78.6 or 59.1 pb on the same independent pseudo-data. The template dependence exceeds the quoted counting uncertainty. A precision projection requires a better constrained continuum shape and rate. The original W spectrum also carries its separate signal-only validation status. [Numerical results and input fingerprints](../analysis/data/bh_pilot/w_closure_9x275.json)

## Reproduce the fit and figure

From the repository root, replay the benchmark with the saved signal spectra, response and file-resolved BH templates. The fit checks that the BH calibration and validation files are disjoint. Its output includes the input digests and random seed.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 upsilon.py background w-closure \
  --output work/bh/w-closure.json
python3 upsilon.py background plot-w-closure work/bh/w-closure.json \
  --output work/bh/w-closure.png
```

To regenerate the BH inputs, process the two public file ranges separately. To read locally staged files, supply their original basenames under `--cache-dir`. [RECO catalogue and access](bh-continuum.md)

```bash
mkdir -p work/bh
for helicity in hminus hplus; do
  for first in 0 20; do
    python3 upsilon.py background template --setting 9x275-hiacc --helicity "$helicity" \
      --selection proton-tagged --start-file "$first" --max-files 20 \
      --w-edges 20 50 55 60 65 100 --output "work/bh/w-${first}-${helicity}.json"
  done
done
```

The signal inputs are the rematched 9 × 275 GeV Υ(1S), Υ(2S) and Υ(3S) tuples. Place them in one directory under the names `1S.root`, `2S.root` and `3S.root`. The signal builder checks each input against the published checksum and event count. [Signal provenance manifest](data/paper-provenance.json)

```bash
python3 analysis/scripts/background/w_signal.py --input-dir PATH_TO_REMATCHED_9x275_TUPLES \
  --output work/bh/w-signal.json
python3 analysis/scripts/background/w_response.py --signal work/bh/w-signal.json \
  --output work/bh/w-response.json
OPENBLAS_NUM_THREADS=1 python3 upsilon.py background w-closure \
  --signal work/bh/w-signal.json --response work/bh/w-response.json \
  --calibration work/bh/w-0-hminus.json work/bh/w-0-hplus.json \
  --validation work/bh/w-20-hminus.json work/bh/w-20-hplus.json \
  --output work/bh/w-closure-from-source.json
```
