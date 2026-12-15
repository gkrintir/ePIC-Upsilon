# Bethe–Heitler continuum under the Υ dielectron peaks

The public ePIC December production simulates the exclusive elastic reaction
e⁻p → e⁻p e⁺e⁻ with the Bethe–Heitler (BH) subprocess. The generated
timelike photon has 8 < Mₑₑ < 14 GeV. The projection covers that generated interval.
Pairs produced outside it can also migrate into the reconstructed fit window.

The [65–100 GeV W-bin study](w-bh-closure.md) fits the peaks over a weighted continuum and tests the extracted Υ(1S) cross section on an independent detector sample.

## Proton-tagged pilot

The pilot uses chunks 0000–0019 from each helicity at each energy (80,000
reconstructed events in total). The rates are the independently integrated
EpIC BH benchmark described below. The acceptance is the fraction of generated
TFoam weight passing the reconstructed 8–12 GeV selection.

| Beams and optics | Unpolarized benchmark σ (pb) | hminus acceptance | hplus acceptance | Luminosity | Expected BH events |
|---|---:|---:|---:|---:|---:|
| 9 × 130 | 14.94 ± 0.35 | 3.31 ± 0.20% | 3.85 ± 0.26% | 10 fb⁻¹ | 5,348 ± 245 ± 126 |
| 9 × 275, high acceptance | 27.27 ± 1.21 | 4.02 ± 0.26% | 4.05 ± 0.22% | 2.5 fb⁻¹ | 2,752 ± 117 ± 123 |

The σ errors are numerical integration errors. The yield errors are finite
detector-template statistics and numerical integration, respectively.
Independent four-body QED integration and Pauli antisymmetrization confirm the
`1.0×` same-species normalization to within a few percent (see
[What can calibrate this rate?](#what-can-calibrate-this-rate)). A few
high-weight events contribute substantially to the template errors.

![Reconstructed dielectron mass distribution with conditional BH normalization](plots/bh-pilot-9x275.png)

At 9 × 275, the reference signal contributes 141.6 selected events over
8–12 GeV. The table integrates the nearest 50 MeV bins to the fitted state mean
± two signal-core widths. Each signal entry is the contribution of that state.
The quoted BH error in each window is from the finite detector template.

| State | Reconstructed mass window (GeV) | Signal from that state | Benchmark BH |
|---|---:|---:|---:|
| Υ(1S) | 9.35–9.55 | 63.6 | 190 ± 54 |
| Υ(2S) | 9.90–10.15 | 19.5 | 159 ± 16 |
| Υ(3S) | 10.20–10.50 | 17.0 | 214 ± 37 |

Replay the high-acceptance plot from the four [saved per-helicity templates](../analysis/data/bh_pilot)
with the following commands. The signal curves show the rematched simulation
bin contents. The signal-only fit sets the counting windows. The comparison
adds the continuum at histogram level.

```bash
mkdir -p work/bh
python3 upsilon.py background project analysis/data/bh_pilot/9x275-hiacc_{hminus,hplus}.json \
  --generator-benchmark --lumi 2.5 --figure28 --output work/bh/pilot.json
python3 upsilon.py background plot work/bh/pilot.json --output work/bh/pilot.png
```

For the complete 4,000-file (4,000,000-event) continuum scan across `9×130` and `9×275-hiacc` (proton-tagged and inclusive) together with simultaneous three-state plus continuum mass fits, background-aware differential unfolding (`pT²`, `|t|`, `W`, `y`), `±2σ` versus `±3σ` mass-window studies, spike-free offline daughter-fiducial excision, and inclusive `10 fb⁻¹` two-energy comparisons, see [Full Υ → e⁺e⁻ reanalysis with Bethe–Heitler continuum](yee-with-bh.md).

## Samples and reconstruction

| Detector setting | Generator beam energies (GeV) | Helicity streams | RECO files |
|---|---|---|---:|
| `9x130` | 9 × 130 | hminus, hplus | 1,000 each |
| `9x275-hiacc` | 9 × 275, high acceptance | hminus, hplus | 1,000 each |
| `9x275-hidiv` | 9 × 275, high divergence | hminus, hplus | 1,000 each |

Each file has 1,000 events. At 9 × 275 the two optics settings process the same
underlying generator events for a given helicity. Choose one optics setting.
The first 1,000 events in each stream confirm identical truth pair masses and
generator weights across these two optics. In those same events the proton tag
and other reconstructed cuts accept 45 hminus and 36 hplus events at high
acceptance, compared with 49 and 45 at high divergence.
[File inventory and listing commands](../inputs/README.md)

The RNTuple adapter applies the full-calorimeter Yee electron ID with native
December track–cluster associations. Both central tracks must pass E/p and
isolation. The scattered electron must be reconstructed centrally or in the
low-Q² tagger. The producer chooses the opposite-sign pair closest to one of the
three Υ masses when several assignments pass. Apply the same algorithm to the
continuum because its choice of pair can affect the shape under the peaks.

The reconstructed mass range is 8–12 GeV, the longitudinal balance cut is
|Σ(E−p_z)−18| ≤ 1.8 GeV, and the W range is 20–70 (20–100) GeV at
9 × 130 (9 × 275). The optional recoil-proton requirement uses the Roman Pot or
off-momentum detector. No signal-truth mass or Q² gate enters the background
selection. These are the analysis cuts for the mass spectrum. The generated
continuum extends to Q² = 10 GeV². [Yee signal definitions](selections-and-normalization.md)

## Run the continuum analysis

Run from the repository root with Python, NumPy, uproot 5 with RNTuple support,
awkward 2, and a PyROOT installation supporting RNTuple RDataFrame. The ePIC
26.12.0 environment matches the detector production. The command below runs a
small high-acceptance proton-tagged pilot, then writes the per-bin weighted
fractions and compares shapes with the stored rematched three-state signal.

```bash
mkdir -p work/bh
for h in hminus hplus; do
  python3 upsilon.py background template --setting 9x275-hiacc --helicity "$h" \
    --selection proton-tagged --max-files 2 --output "work/bh/$h.json"
done
python3 upsilon.py background project work/bh/hminus.json work/bh/hplus.json \
  --figure28 --output work/bh/shapes.json
```

Use `--selection inclusive` to drop the recoil tag. Omit `--max-files` for the
full sample. Each helicity and optics sample is approximately 250 GB, and
the full inventory totals 1.51 TB. The producer stages one RECO file at a time
over HTTPS.
`--cache-dir DIR` reads files with the original basenames from local storage.
Templates record each input URL, generated count and weight moments.
The Figure 28 comparison accepts proton-tagged 9 × 275 high acceptance, matching
the stored signal. Other settings produce a continuum template without this flag.

## Event weights and absolute normalization

EpIC stores two quantities in different places. For individual events it writes
the relative TFoam weight to the HepMC `GenCrossSection` slot. This survives in
the RECO event's `GPStringKeys` / `GPStringValues`. Its first numeric value
varies between events. The ROOT `EventHeader.weight` is unity throughout the
pilot. In the first 9 × 130 hminus chunk, 105 of 1,000 TFoam weights exceeded
one, the largest was 15.52, and their sum was 1,146.73. For a complete original
EpIC run the integrated cross section and integration error are separate
run attributes reported in nb. [EpIC writer at v1.1.8](https://github.com/pawelsznajder/epic/blob/a57dc34c4de6efaf4688ac79f708fad9ac2e988f/src/modules/writer/WriterHepMC3.cpp)

For an unpolarized beam, the number in reconstructed mass bin $i$ is

$$
 B_i = 1000 L_{\rm fb^{-1}} \sum_{h=+,-} \frac{1}{2}\,\sigma_{h,{\rm pb}}\,
 \frac{\sum_{j\in i,h}w_j}{\sum_{j\in {\rm generated},h}w_j}.
$$

Use the denominator for the files actually processed, including every failed
reconstruction. The helicity runs share the luminosity equally. The generator
already includes production of the electron pair. The JSON gives each helicity's
integration error as a coherent one-sigma bin shift and reports a separate
finite-template MC error on the ratio. A bin with zero pilot entries has no
estimated variance from this plug-in calculation and supplies no upper limit.

**Original production integrals.** If the two original pre-afterburner EpIC
HepMC3 ASCII files are available, audit them and pass both records to the
projector. The audit checks the generated pair-mass interval, final state, beam energy,
helicity, completeness and event weights. The projection matches the per-chunk
weight sums and squared-weight sums to the detector files before accepting the
rate. The conversion from nb to pb happens once in the audit.

```bash
for h in hminus hplus; do
  python3 upsilon.py background audit "9x275_ddvcs_ee_bhonly_$h.hepmc" \
    --energy 9x275 --helicity "$h" > "work/bh/run-$h.json"
done
python3 upsilon.py background project work/bh/hminus.json work/bh/hplus.json \
  --generator work/bh/run-hminus.json --generator work/bh/run-hplus.json \
  --figure28 --lumi 2.5 --output work/bh/production.json
```

**Independent generator benchmark.** The high-mass production request gives
four steering cards and event counts. It supplies no integrated production
values. The public stock EpIC v1.1.8 rejects this same-lepton final state. An
independent integration with that check lifted is available for studying the
consequences of the generator model. Invoke it explicitly. The output records
its assumptions and table checksum. [Integration details and seed checks](bh-generator-benchmark.md)

```bash
python3 upsilon.py background project work/bh/hminus.json work/bh/hplus.json \
  --generator-benchmark --lumi 2.5 --figure28 --output work/bh/benchmark.json
python3 upsilon.py background plot work/bh/benchmark.json --output work/bh/benchmark.png
```

## What can calibrate this rate?

- **Exact four-body QED and HERA H1 elastic data:** Anchored against H1 elastic
  $ep \to e\mu^+\mu^-p$ measurements across `5.0–15.9 GeV` (exact four-body QED
  $24.61 \pm 0.29\text{ pb}$ and `BDP ⊗ EPA` $24.23 \pm 0.05\text{ pb}$ vs
  `GRAPE v1.1` $24.6 \pm 0.3\text{ pb}$ and H1 data $25.3 \pm 1.0 \pm 3.5\text{ pb}$;
  Table 5 five-bin $\chi^2/\text{ndf} = 0.61/5$ at `1.0×` vs `40.10/5`, a
  **`6.28σ` exclusion** of `0.5×`), labeled four-body QED gives
  `14.50 ± 0.05 pb` at `9×130` (`−2.95%` relative to the `14.94 ± 0.35 pb`
  conditional `EpIC` benchmark used; `+1.47%` vs the `14.29 ± 0.15 pb`
  eight-seed inverse-variance `EpIC` mean) and `24.38 ± 0.08 pb` at `9×275`
  (`−10.58%` relative to the `27.27 ± 1.21 pb` conditional `EpIC` benchmark
  used; `−3.70%` vs the `25.32 ± 0.28 pb` eight-seed inverse-variance `EpIC`
  mean). [H1, *Phys. Lett. B* 583 (2004) 28](https://arxiv.org/abs/hep-ex/0311015) · [Full QED & HERA validation](bh-generator-benchmark.md#first-principles-qed-and-hera-experimental-validation)
- **Public lower-mass EpIC cards and Deja et al. DDVCS benchmarks:** The public
  lower-mass EpIC logs cover $2 < Q'^2 < 18\text{ GeV}^2$, while Deja et al.,
  Table II, quote `3.9` and `4.7 pb` at `5×41` and `10×100 GeV` for
  $2.25 < Q'^2 < 9\text{ GeV}^2$ with BH-suppressing cuts. Neither can be scaled
  linearly by mass-window width without evaluating the full QED matrix element.
  [Production cards and logs](https://github.com/eic/DDVCSdataset/tree/59bcfea10c5974b2e6dbb0466056051e81c0cf17) · [*Phys. Rev. D* 107, 094035](https://arxiv.org/abs/2303.13668)
- **Identical-electron Pauli antisymmetrization (`1.0×`, not `0.5×`) and $Q^2$ matching:**
  In $e^-p \to e^-p\,e^-e^+$, integrating $\frac{1}{2!}|\mathcal{M}_{\text{dir}} - \mathcal{M}_{\text{ex}}|^2$
  over unordered central dielectron acceptance ($8 \le M_{ee} \le 12\text{ GeV}$,
  $\min p_{T,e} > 1.8\text{ GeV}$, $|\Delta\eta_{ee}| < 2.8$) across eight CRN
  seeds yields a ratio to the `EpIC` labeled rate of **`1.0026 ± 0.0007`**
  (`9×130`) and **`1.0018 ± 0.0005`** (`9×275`) for $Q^2 < 0.05\text{ GeV}^2$,
  and **`1.0276 ± 0.0043`** and **`1.0216 ± 0.0030`** for $Q^2 < 1\text{ GeV}^2$
  (with exclusive $Q^2$ slices folded against the selected sample's weighted
  $Q^2$ distribution rather than applying the full-box $Q^2 < 10$ ratio
  directly). Combined H1+ZEUS photoproduction data directly confirm `1.0×` in
  the identical-electron channel ($\sigma(e^+e^-) = 0.68 \pm 0.04 \pm 0.03\text{ pb}$
  vs `1.0× GRAPE` $0.69 \pm 0.02\text{ pb}$, excluding `0.5×` at **`6.57σ`**).
  [EpIC issue 33](https://github.com/pawelsznajder/epic/issues/33) · [Heller, Keil & Vanderhaeghen, *Phys. Rev. D* 104, 073007 (2021)](https://arxiv.org/abs/2108.02088) · [H1+ZEUS, *JHEP* 0910 (2009) 013](https://arxiv.org/abs/0907.3627)
- **ZEUS $\Upsilon$ photoproduction $B/S$ and sideband calibration:** In
  `9.0–10.7 GeV` ($60 < W < 130\text{ GeV}$, $Q^2 < 1\text{ GeV}^2$,
  $p_T > 1.5\text{ GeV}$, $|\Delta\eta| \le 1.5$), ZEUS observed `159` events
  and extracted $S_{\Upsilon(1\text{S}+2\text{S}+3\text{S})} = 41 \pm 13$
  ($B = 159 - S = 118 \mp 13$ prior to the `~25%` proton-dissociation
  correction). With `lAger` $\sigma(\gamma p \to \Upsilon p)$ anchored to HERA,
  our `1.0×` ePIC `9×275` ratio under ZEUS kinematic cuts ($B/S = 2.77$)
  predicts $S = 42.2$ (`+0.09σ`), whereas `0.5×` ($B/S = 1.385$) requires
  $S = 66.7$ (`+1.97σ` tension; **`9.30σ` combined HERA exclusion** across H1,
  H1+ZEUS, and ZEUS). In collider data, floating the continuum normalization in
  the mass sidebands absorbs residual `~5%–15%` higher-order QED and
  high-$Q^2$ exchange variations while keeping the conditional `EpIC` benchmark
  until the original production logs are archived. [ZEUS, *Phys. Lett. B* 680 (2009) 4](https://arxiv.org/abs/0903.4205)

### Identical-electron assignment check

Using the head-on truth collection in chunk 0000 from each sample, we exchanged
the scattered electron and the negative daughter of the timelike photon. We
then reapplied the generated mass, Q², t, y, xB and decay-angle cuts. At
9 × 130 the alternative assignment passed for 100 of 1,000 hminus events
and 99 of 1,000 hplus events, or 10.66% and 10.93% of the respective
generator weights. At 9 × 275 the counts were 76 and 72, or 6.35% and 6.81%.
Both optics gave the same results. Once central daughter $p_T > 1.8\text{ GeV}$
and $|\Delta\eta_{ee}| < 2.8$ cuts are applied, this kinematic overlap drops
below `0.01%`, and full Pauli antisymmetrization with direct–exchange
interference gives `1.0018–1.0026×` ($Q^2 < 0.05\text{ GeV}^2$) and
`1.0216–1.0276×` ($Q^2 < 1\text{ GeV}^2$) relative to the labeled generator rate.
[Reproduce the overlap check on RECO files](../analysis/scripts/background/check_pair_assignment.py) · [Reproduce the QED amplitude check](../analysis/scripts/background/verify_bh_qed_benchmark.py)

## Fitting the three mass peaks in reconstructed W bins

The separate [joint mass and W fit](w-bh-closure.md) gives the extracted photoproduction cross section. An additional check fits four independent event yields in each reconstructed W bin. The 8–12 GeV mass spectrum uses 50 MeV bins. Training halves of the three rematched signal samples supply the line shapes and the held-out halves supply the signal pseudo-data. The BH yield floats in each W bin. The reference BH shape uses 100 MeV Gaussian smoothing of the weighted detector template.

In the highest reconstructed W bin, the pseudo-data contain 24.02 Υ(1S) events across 8–12 GeV. With matching BH shapes, the fit gives 24.10 events with a statistical profile interval of 12.48–36.54. With an independent weighted BH sample, the very same fitted template gives 6.09 Υ(1S) events. Smoothing this second sample before injecting it gives 2.13 fitted events. This checks how the limited detector statistics and the template choice affect signal extraction.

The [saved mass-fit results](../analysis/data/bh_pilot/w_mass_fit_validation.json) also contain 1,000 Poisson pseudo-experiments and 300 resamples of simulation files. The Poisson toys test counting fluctuations with fixed shapes. Each file resample recomputes the BH template and its generated-weight denominator with the same multiplicities.

```bash
data=analysis/data/bh_pilot
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 analysis/scripts/background/w_mass_fit.py \
  --signal "$data/w_signal_9x275.json" \
  --bh "$data/w_9x275-hiacc_hminus.json" "$data/w_9x275-hiacc_hplus.json" \
  --validation-bh "$data/w_validation_9x275-hiacc_hminus.json" "$data/w_validation_9x275-hiacc_hplus.json" \
  --output work/bh/w-mass-fit-validation.json
```
