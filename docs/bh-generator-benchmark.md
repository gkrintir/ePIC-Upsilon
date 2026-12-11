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
generation to run. The same-flavour exchange terms and their interference consequently require
a separate physics calculation. The uncertainty reported here measures Monte Carlo
integration only. The physical same-flavour normalization needs independent
validation. [EpIC issue 33](https://github.com/pawelsznajder/epic/issues/33)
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
