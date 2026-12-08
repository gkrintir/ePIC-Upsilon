# Does the EDM preserve the original generated τ decays?

We traced the npsim inputs named in the production metadata to the original, afterburned HepMC3 ROOT trees. The comparison below checks two specific links in the analysis. First, do the τ decay particles and vertices survive the transfer into EDM? Second, do the public direct-ee files and the ditau source sample describe the same ep scattering kinematics? The [archive-wide checks](GEN_ARCHIVE.md) examine all three million source records.

## Original ditau HepMC3 → EDM

For each of the ten generator runs at each optics setting, we selected public detector chunks 0000 and 0050. The reader extracts the generator filename and skip count from the stored npsim command. It checks the block length, event numbers, units, signed PDG IDs, statuses and every parent relation. The HepMC3 links use positive particle IDs and negative vertex IDs. The EDM comparison removes simulator-only particles and remaps indices within the verified `MCParticles` collection. No reconstructed candidates enter the test.

| Configuration | Matched events | Matched generator particles | Events with a PDG, status, order or parent mismatch | Events with any momentum difference >10 keV | Largest component difference (GeV) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 9 × 130 ep | 20,000 | 314,768 | 0 | 0 | 0.00000388 |
| 9 × 275 high acceptance | 20,000 | 314,903 | 0 | 1 | 0.03191 |
| 9 × 275 high divergence | 20,000 | 314,903 | 0 | 1 | 0.04713 |

The two events above 10 keV involve daughters of transported $K_S^0$ particles. The [cascade comparison](GEN_CASCADES.md) checks energy and momentum balance against the $K_S^0$ momentum at its decay. Across all 120,000 τ legs in this sample, both the production position and the decay position agree exactly between the two records. The largest absolute difference in production time after converting HepMC length to nanoseconds is $1.45 \times 10^{-8}$ ns.

The [machine-readable comparison](gen_validation/source_to_edm.json) reports counts, maximum residuals and ee control angular distributions for each optics setting. The momentum residual is the largest absolute difference over all generator particles and all three Cartesian components. HepMC truth energy is read directly. EDM truth energy follows from the momentum and signed mass, including the spacelike virtual photon.

### Where the flight information is missing

In an original event the τ is a status-2 particle with a production vertex and an end vertex. The presence of two vertex **IDs** is insufficient for a lifetime measurement. [HepMC3](https://github.com/hep-mirrors/hepmc3/blob/master/src/GenVertex.cc) treats an all-zero stored vertex four-position as unset. The effective position then comes from an ancestor or the event position. We separately resolve both vertices before taking their distance. In the matched input the τ decay and production coordinates coincide exactly. The corresponding EDM τ start and endpoint coincide too. The afterburner supplies a varying primary position across events.

This localizes the absence of flight to the afterburned input, before npsim and detector reconstruction. The `*.hist.root` before/after vertex plots describe the interaction vertices on the beam sides. The [upstream histogrammer](https://github.com/eic/afterburner/blob/0b76b043eaa655f970d2aa37ccf8259ea6845bf3/cpp/benchmark/Histogrammer.cc) does not fill these histograms with τ decay positions. An event-level record preceding conversion, plus the actual decay configuration, is needed to distinguish where in the earlier generation and conversion chain the displacement was omitted. These files cannot validate a displaced-τ reconstruction efficiency.

## Independent direct-ee source control

The public [JLab Υ(1S) EVGEN directory](https://dtn2304.jlab.org:8443/jlab-osdf-ro/eic/EPIC/volatile/EVGEN/EXCLUSIVE/UPSILON_ABCONV/eSTARlight1.3.0-1.0/Upsilon1S/) contains separate direct Υ → ee records. At each optics setting we compared a full dielectron run with its ditau counterpart by event number, giving 100,000 paired events. We selected e′ from the incoming electron's vertex and p′ from the incoming proton's vertex, and summed the two signed decay legs at the hard vertex. The dielectron and ditau hypotheses were verified independently from the source PDG IDs and statuses.

| Configuration | Matched entries | Largest component difference for incoming e,p and outgoing e′,p′ (GeV) | Largest component difference for the sum of the two decay legs (GeV) |
| --- | ---: | ---: | ---: |
| 9 × 130 ep | 100,000 | 0 | 2.13 × 10⁻¹⁴ |
| 9 × 275 high acceptance | 100,000 | 0 | 4.26 × 10⁻¹⁴ |
| 9 × 275 high divergence | 100,000 | 0 | 3.55 × 10⁻¹⁴ |

The paired samples compared here share the hard scattering event by event within numerical precision. This is a useful differential control for the link to the ee analysis. It does not establish identical decay angular distributions, τ polarization, acceptances, branching weights or absolute signal yields. The two 9 × 275 optics configurations are correlated.

### Same hard event, different decay angles

Define θ* as the angle between the negative decay leg (τ⁻ or e⁻) and the virtual photon $q=k-k'$ **in the pair rest frame**. Both inputs are original four-vectors. The scalar-product calculation is invariant under the beam crossing transformation. For $V=p_{-}+p_{+}$ and $M^2=V^2$, use the Minkowski scalar product to define $E_{-}^{*}=p_{-}\cdot V/M$ and $E_{q}^{*}=q\cdot V/M$. Then

$$
\cos\theta^*=\frac{E_{-}^{*}E_{q}^{*}-p_{-}\cdot q}{\sqrt{[(E_{-}^{*})^2-p_{-}^2][(E_{q}^{*})^2-q^2]}}.
$$

| Optics (100,000 matched pairs each) | ττ mean cos²θ* | ee mean cos²θ* | Within-event ττ minus ee |
| --- | ---: | ---: | ---: |
| 9 × 130 ep | 0.33365 ± 0.00094 | 0.39715 ± 0.00099 | −0.06350 ± 0.00137 |
| 9 × 275 high acceptance | 0.33323 ± 0.00094 | 0.39618 ± 0.00099 | −0.06294 ± 0.00136 |
| 9 × 275 high divergence | 0.33323 ± 0.00094 | 0.39618 ± 0.00099 | −0.06294 ± 0.00136 |

Errors are standard errors across the generated events of each run. The last column uses the differences within each matched pair. The two 9 × 275 rows describe the same hard events. The ττ moment is close to 1/3, the value for a uniform cos θ* distribution. For illustration, a massless distribution proportional to 1 + cos²θ* gives 2/5. These references do not determine the generator's spin configuration or validate either model. The measured difference establishes that a transfer of ee acceptance to ττ would need to account for the different angles as well as the τ decay products.

![Generated negative-leg angular distributions in the same hard events](gen_validation/source_angles.png)

## Reproduction

Use the original τ generator inputs described in the [archive census](GEN_ARCHIVE.md). Keep them outside the repository. The matching reads local HepMC and EDM files without needing a detector software installation. The following Bash commands download the three **public ee control files**. `gen` is a directory tree holding one copy of each verified τ source file. `cache` holds the EDM chunks for this check.

```bash
set -e
gen=/path/to/extracted-source
cache=/path/to/cached-edm
out=work/ditau/gen-comparison
mkdir -p "$out/ee"
base=https://dtn2304.jlab.org:8443/jlab-osdf-ro/eic/EPIC/volatile/EVGEN/EXCLUSIVE/UPSILON_ABCONV/eSTARlight1.3.0-1.0/Upsilon1S
controls=()
for conf in "9x130 hiAcc 9To130_ip6_ep_130x10" \
            "9x275 hiAcc 9To275_ip6_hiacc_275x10" \
            "9x275 hiDiv 9To275_ip6_hidiv_275x10"; do
  read -r beam optics tau <<< "$conf"
  name=eSTARlight1.3.0-1.0_Upsilon1S_${beam}_q2_0to0.01_${optics}_ab_run000.hepmc3.tree.root
  curl --fail --location --silent --show-error \
    "$base/$beam/q2_0to0.01/$optics/$name" -o "$out/ee/$name"
  source0=$(find "$gen" -name "eic_slight_Upsilon1S_${tau}_0.hepmc3.tree.root" -print -quit)
  controls+=(--ee-control "$source0" "$out/ee/$name")
done
mapfile -t sources < <(find "$gen" -name 'eic_slight_Upsilon1S_*x10_[0-9].hepmc3.tree.root' | sort)
python -m extensions.ditau.gen_source --gen "${sources[@]}" \
  --edm "$cache"/eic_slight_Upsilon1S_*.{0000,0050}.eicrecon.edm4eic.root \
  "${controls[@]}" --aggregate-public --jobs 2 --out "$out/source_to_edm.json"
```

The angular distributions can also be drawn from the committed result alone.

```bash
python -m extensions.ditau.plot_gen_source \
  extensions/ditau/gen_validation/source_to_edm.json work/ditau/gen-comparison/source_angles.png
```
