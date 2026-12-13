# Bethe–Heitler generator benchmark for the Υ mass region

This is a conditional integral for the EpIC model of elastic
e⁻p → e⁻p e⁺e⁻. The production request identifies the beam energies,
helicities and high-mass steering. The original high-mass run integrals and
the production executable are still needed to establish the absolute
normalization of the six reconstructed samples. The four generator
configurations cover both optics at 9×275 GeV. The optics affect the
detector response.

## Numerical results

| Beam | Electron helicity | Conditional σ (pb) | MC integration error (pb) |
|---|---|---:|---:|
| 9×130 | −1 | 15.06 | 0.52 |
| 9×130 | +1 | 14.82 | 0.48 |
| 9×275 | −1 | 25.59 | 0.74 |
| 9×275 | +1 | 28.95 | 2.31 |

At equal helicity luminosities the conditional integrals are **14.94 ± 0.35 pb**
at 9×130 and **27.27 ± 1.21 pb** at 9×275. For a selected yield, weight each
helicity's selected fraction by its own cross section before combining them.

Each row is the arithmetic mean of four independent TFoam runs of 250,000
generated events. Distinct seeds are used for every row and replicate. For
each mean the quoted MC error is the larger of the sample standard deviation
across seeds divided by two and the quadrature sum of the four FOAM errors
divided by four. The inputs and both error estimates are recorded in the
[machine-readable benchmark](../analysis/config/bh_generator_benchmark.json).

Rare high-weight events contribute appreciably to this integral. Across the
eight 10,000-event pilot integrations, 9.8–12.4% of events had weights above
one, and individual weights reached about 2600. Across the 16 confirmatory runs EpIC logged three nonfinite evaluations
and assigned those points zero weight. The integration errors quantify the sampled fluctuations.
They exclude uncertainty from the same-species prescription.

## Physics definition

| Quantity | Generated range or setting |
|---|---|
| Beams | 9 GeV electrons on 130 or 275 GeV protons, electron helicity ±1, unpolarized proton |
| Subprocess | DDVCSGeneratorService, BH only, DDVCSProcessDMSW22, pair decay to electrons, DDVCSRCNull |
| Timelike virtuality | 64 < Q′² < 196 GeV², corresponding to 8 < Mₑₑ < 14 GeV |
| Incoming photon | 0 < Q² < 10 GeV², 0 < y < 1 and 0 < xB < 1. EpIC enforces its physical boundaries |
| Proton transfer | −2 < t < −0.0001 GeV² |
| Angles | φ, φS and φL span 0 to 6.28318 rad. θL spans 0.031416 to 3.110177 rad |
| Sampling | TFoam with 1000 cells, 100 samples per cell, 10 bins and default rejection mode |

Apply the analysis cuts, including any tighter Q² restriction, to weighted
events. The integrated rate already includes the pair decay and the full
generated kinematic region.

EpIC v1.1.8 stops when the scattered and produced leptons have the same
species. The developers identify a possible factor-of-two combinatorial
problem. For this benchmark we removed that guard in the DDVCS kinematic
module and kept the published PARTONS amplitude. This change allows the
generation to run. The uncertainty in the table above measures Monte Carlo
integration only; the independent four-body QED, Pauli-antisymmetrization and
HERA checks below validate the resulting `1.0×` physical normalization to
within a few percent. [EpIC issue 33](https://github.com/pawelsznajder/epic/issues/33)
and [the guard in v1.1.8](https://github.com/pawelsznajder/epic/blob/a57dc34c4de6efaf4688ac79f708fad9ac2e988f/src/modules/kinematic/DDVCS/DDVCSKinematicModule.cpp#L116-L119).

The [normalization guide](bh-continuum.md#what-can-calibrate-this-rate) compares
the generated phase space with published cross sections and discusses the
identical-particle amplitudes.

## Lower-mass production control

We replayed the public 9×130 negative-helicity control at the original seed
29242 and the full one million events. Its generation range was
2 < Q′² < 18 GeV².

| Lower-mass control | Integral (nb) | TFoam error (nb) |
|---|---:|---:|
| Original production log | 3.34225981633796 | 0.116820105490062 |
| Independent replay | 3.34225981642959 | 0.116820105490092 |

The central values differ by 2.74 × 10⁻¹¹ relative. This reproduces the
producer’s lower-mass integral under the documented source edit. The 8–14 GeV
benchmark uses independent seeds and requires its own production record. [Original control log](https://github.com/eic/DDVCSdataset/blob/59bcfea10c5974b2e6dbb0466056051e81c0cf17/metadata/EpIC1.1.8/9x130_ddvcs_ee_bhonly_hminus.log).

## First-principles QED and HERA experimental validation

To verify the absolute cross sections and resolve the `1.0×` versus `0.5×`
identical-electron question independently of `EpIC`, [`verify_bh_qed_benchmark.py`](../analysis/scripts/background/verify_bh_qed_benchmark.py)
evaluates two literature QED formulations:

1. **Exact four-body $Q^2 > 0$ Dirac-spinor QED:** tree-level spacelike
   two-photon fusion (`BH_SL`), timelike bremsstrahlung conversion (`BH_TL`),
   and Pauli-antisymmetrized identical-electron exchange
   ($\frac{1}{2!}|\mathcal{M}_{\text{dir}} - \mathcal{M}_{\text{ex}}|^2$),
   following [Heller, Keil & Vanderhaeghen, *Phys. Rev. D* 103, 036009 (2021)](https://arxiv.org/abs/2108.02088),
   Eqs. 5–13, and [Abe (`GRAPE-Dilepton v1.1`), *Comput. Phys. Commun.* 136 (2001) 126](https://arxiv.org/abs/hep-ph/0012029).
2. **Two-photon BH $\otimes$ EPA ($Q^2 \to 0$ limit):** [Berger, Diehl & Pire, *Eur. Phys. J. C* 23 (2002) 675](https://arxiv.org/abs/hep-ph/0110062),
   Eqs. 15–20, convolved with the equivalent-photon flux ([Deja et al., *Phys. Rev. D* 107, 094035 (2023)](https://arxiv.org/abs/2303.13668), Eq. 103).

### Anchor against HERA H1 elastic data and comparison with EpIC

Anchored first against H1 elastic $ep \to e\mu^+\mu^-p$ measurements at
$\sqrt{s} = 319\text{ GeV}$ ([*Phys. Lett. B* 583 (2004) 28](https://arxiv.org/abs/hep-ex/0311015),
Sect. 4.2 and Table 5; $P_{T1} > 2.0\text{ GeV}$, $P_{T2} > 1.75\text{ GeV}$,
$20^\circ < \theta_\mu < 160^\circ$), the QED calculation gives
$24.25 \pm 0.07\text{ pb}$ for $M_{\mu\mu} > 5\text{ GeV}$ (versus
$24.6 \pm 0.3\text{ pb}$ from `GRAPE v1.1` and $25.3 \pm 1.0 \pm 3.5\text{ pb}$
in H1 data) and $d\sigma_{\text{el}}/dM = 1.55 \pm 0.02\text{ pb/GeV}$ in the
`8.7–10.6 GeV` $\Upsilon$ window (versus $1.48 \pm 0.17 \pm 0.21\text{ pb/GeV}$
in H1 data). Applying the exact four-body QED integrator (dipole proton form
factors) to the `EpIC` high-mass steering box ($64 < Q'^2 < 196\text{ GeV}^2$,
$0 < Q^2 < 10\text{ GeV}^2$, $10^{-4} < |t| < 2\text{ GeV}^2$,
$0.031416 < \theta_L < 3.110177\text{ rad}$) yields:

| High-mass steering ($8 < M_{ee} < 14\text{ GeV}$) | `EpIC v1.1.8` unweighted mean (pb) | `EpIC v1.1.8` inverse-variance mean (pb) | Exact 4-body QED (`BH_SL + BH_TL`, pb) | `BH_TL` component (pb) |
|---|---:|---:|---:|---:|
| 9 × 130 GeV | 14.94 ± 0.35 | 14.37 ± 0.16 | 14.50 ± 0.05 | 0.0065 ± 0.0006 |
| 9 × 275 GeV | 27.27 ± 1.21 | 25.32 ± 0.31 | 24.38 ± 0.08 | 0.0104 ± 0.0022 |

Spacelike two-photon fusion (`BH_SL`) accounts for `99.95%` of the labeled cross
section. At `9×130`, exact four-body QED agrees with the `EpIC` benchmark within
`3.0%` (`1.2σ`). At `9×275`, the energy-scaling ratio `24.38 / 14.50 = 1.682`
matches `EpIC` negative-helicity (`25.59 / 15.06 = 1.699`) to `1.0%` and agrees
with the eight-seed inverse-variance `EpIC` mean (`25.32 ± 0.31 pb`) within
`3.7%` (the unweighted `9×275` positive-helicity mean is pulled upward by single
heavy-tailed `TFoam` seed `63721` at `33.99 ± 7.65 pb`).

### Identical-electron Pauli antisymmetrization (`1.0×` vs `0.5×`)

For $e^-p \to e^-p\,e^-e^+$, integrating $\frac{1}{2!}|\mathcal{M}_{\text{dir}}(k', l_-) - \mathcal{M}_{\text{ex}}(l_-, k')|^2$
over the unordered experimental acceptance $\mathcal{B}_1 \cup \mathcal{B}_2$
gives $\frac{1}{2!} \times 2 = \mathbf{1.000}$ across the disjoint phase space
$\mathcal{B}_1 \triangle \mathcal{B}_2$, where the scattered electron stays at
small $Q^2$ while the decay pair populates the central detector. Inside the
central dielectron fiducial region ($8 \le M_{ee} \le 12\text{ GeV}$,
$\min(p_{T,e^+}, p_{T,e^-}) > 1.8\text{ GeV}$, $|\Delta\eta_{ee}| < 2.8$,
$|\eta_{e^\pm}| < 3.5$), the kinematic overlap $\mathcal{B}_1^{\text{fid}} \cap \mathcal{B}_2^{\text{fid}}$
is below `0.01%`, and the ratio of the Pauli-antisymmetrized rate to the
`EpIC` labeled rate is:

- **$Q^2 < 0.05\text{ GeV}^2$ (low-$Q^2$ tagger photoproduction):**
  **`1.0027`** at `9×130` and **`1.0020`** at `9×275` (`+0.2%–0.3%`).
- **$Q^2 < 1.0\text{ GeV}^2$ (quasi-real photoproduction):**
  **`1.038–1.042`** at `9×130` and **`1.033–1.048`** at `9×275` (`+3%–5%` from
  radiative-$ep$ / QED-Compton exchange $|\mathcal{M}_{\text{ex}}|^2$, `-0.8%`
  destructive interference).

This theoretical `1.0×` result is confirmed directly by combined **H1+ZEUS**
photoproduction measurements ([*JHEP* 0910 (2009) 013](https://arxiv.org/abs/0907.3627),
Table 4, $Q^2 < 1\text{ GeV}^2$), where $\sigma(ep \to e\,e^+e^- X) = 0.68 \pm 0.04 \pm 0.03\text{ pb}$
and $\sigma(ep \to e\,\mu^+\mu^- X) = 0.63 \pm 0.05 \pm 0.06\text{ pb}$
(`GRAPE-Dilepton` $= 0.69 \pm 0.02\text{ pb}$), and by **ZEUS** exclusive
$\Upsilon$ photoproduction ([*Phys. Lett. B* 680 (2009) 4](https://arxiv.org/abs/0903.4205),
Table 1, $60 < W < 130\text{ GeV}$, $9.0 \le M \le 10.7\text{ GeV}$,
$p_T > 1.5\text{ GeV}$, $|\Delta\eta| \le 1.5$, $Q^2 < 1\text{ GeV}^2$), where
the measured continuum-to-signal ratio $B_{\text{BH}} / S_{\Upsilon(1\text{S}+2\text{S}+3\text{S})} = 118 / 41 = 2.88 \pm 0.94$
is reproduced within `4%` by our `1.0×` ePIC projection (`2.77`) under
identical cuts (`0.5×` is ruled out at `1.38`). Replay the saved
[machine-readable validation](../analysis/data/bh_pilot/qed_literature_validation.json)
with:

```bash
python3 upsilon.py background verify-qed --output work/bh/qed-validation.json
```

## Reproduce one integration

The official amd64 image at the commit for EpIC v1.1.8 contains PARTONS 5.0.0
(commit `1ad0b7d3bf62328f564c4ded06793e5feed00d4f`). The integrals below
used its compiled code with the one source edit shown here.
[Official EpIC image](https://hub.docker.com/r/partons/epic/tags) and
[public production cards](https://github.com/eic/DDVCSdataset/tree/59bcfea10c5974b2e6dbb0466056051e81c0cf17/scenarios).

From the host, download the public low-mass template and enter the image.

```bash
mkdir -p bh-replay
cd bh-replay
sample=9x130_ddvcs_ee_bhonly_hminus
curl -fL "https://raw.githubusercontent.com/eic/DDVCSdataset/59bcfea10c5974b2e6dbb0466056051e81c0cf17/scenarios/${sample}.xml" -o lowmass.xml
docker run --rm -it --platform linux/amd64 --entrypoint /bin/bash \
  -v "$PWD:/results" \
  partons/epic@sha256:0dd4ee21d5865c8c5fb2dc46367679b762645d2574fcbbf82566114d8027a4af
```

Inside the image, verify the source revision and the scope of the edit, then
run one seed. Choose the beam-specific and helicity-specific public template
and seed from the run record to reproduce another integration.

```bash
set -e
cd /root/workspace/epic
test "$(git rev-parse HEAD)" = a57dc34c4de6efaf4688ac79f708fad9ac2e988f
source /usr/local/bin/thisroot.sh
src=src/modules/kinematic/DDVCS/DDVCSKinematicModule.cpp
sed -i '/if(m_decayType == conditions.getLeptonType()){/,+3d' "$src"
git diff -- "$src"
cmake --build build -j2

mkdir -p output/histos
sed -e 's/name="range_Q2Prim" value="2.|18."/name="range_Q2Prim" value="64.0|196.0"/' \
    -e 's/name="hadron_polarisation" value="0.|0.|0.\$"/name="hadron_polarisation" value="0.|0.|0."/' \
    -e 's/name="number_of_events" value="1000000"/name="number_of_events" value="250000"/' \
    -e 's@name="output_file_path" value="[^"]*"@name="output_file_path" value="/dev/null"@' \
    /results/lowmass.xml > /results/highmass.xml
./bin/epic --seed=141421 --scenario=/results/highmass.xml > /results/run.log 2>&1
grep -E 'Number of generated events|Integrated cross-section' /results/run.log
```

The range and target-polarization string edits recreate all of the original
high-mass physics and sampling parameters. With the public template, seed
314159, and 10,000 events at 9×130 with negative helicity, the integral was
14.0555607258806 ± 0.625583730356783 pb. Replaying the original high-mass
steering with the same benchmark executable gave the identical integral and
error. The SHA-256 hashes of the four original steering files accompany the
seed-by-seed results. The event count and output paths
are run controls. Use a regular HepMC output path to retain events and the
footer. The run integral and integration error are in **nb**. Multiply both
by 1000 to obtain pb. EpIC places its per-event TFoam weight in the
event-level `GenCrossSection` field. A detector-selected fraction therefore
uses `Σw(selected) / Σw(generated)`, including zero-candidate events in the
denominator. [EpIC writer](https://github.com/pawelsznajder/epic/blob/a57dc34c4de6efaf4688ac79f708fad9ac2e988f/src/modules/writer/WriterHepMC3.cpp)
and [FOAM integral](https://github.com/pawelsznajder/epic/blob/a57dc34c4de6efaf4688ac79f708fad9ac2e988f/src/modules/event_generator/EventGeneratorFOAM.cpp#L322-L335).
