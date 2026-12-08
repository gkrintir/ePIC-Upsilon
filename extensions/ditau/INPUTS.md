# Υ(1S) → ττ inputs

Download the complete RECO file list as plain text, with one ROOT-file URL per line and 1,000 files per beam and optics setting. Use the [HTTPS list](reco-files-https.txt) for direct downloads or the [XRootD list](reco-files-xrootd.txt) for ROOT jobs. Both lists follow the pinned catalogue order.

The [upstream file list](https://github.com/rahmans1/upsilon-analysis-example/blob/185c71e9a5d527a12367f5a2c5995d9347a8f871/lists/upsilon-1M.files.txt.gz) records the JLab read-only door on 8 December 2026 at 16:55:25 UTC. Its 17,999 entries include three exclusive Υ(1S) → ττ productions. The local `catalogue.txt.gz` contains their 3,000 literal size/path rows in upstream order. It identifies files independently of software releases, aliases and future changes to the directory listing.

| Sample | Generated beams (GeV) | IP6 optics | Runs | Files | Bytes |
| --- | --- | --- | ---: | ---: | ---: |
| `exclusive-Upsilon1S-Ditau` | 9 × 130 | ep | 10 | 1,000 | 252,064,718,655 |
| `exclusive-Upsilon1S-hiacc-Ditau` | 9 × 275 | high acceptance | 10 | 1,000 | 234,240,608,247 |
| `exclusive-Upsilon1S-hidiv-Ditau` | 9 × 275 | high divergence | 10 | 1,000 | 234,267,439,368 |

Run these commands from the repository root. Each selection covers one optics setting. `--offset` indexes the original list, `--stride` spaces the selected entries and `--limit` caps their count. These options also produce disjoint, reproducible batch inputs.

```bash
python3 extensions/ditau/samples.py
python3 extensions/ditau/samples.py --sample exclusive-Upsilon1S-Ditau \
  --protocol https --stride 100 --output work/ditau/pilot.json
python3 extensions/ditau/samples.py --sample exclusive-Upsilon1S-hiacc-Ditau \
  --offset 100 --limit 25 --output work/ditau/hiacc-files-100-124.json
```

The first selection takes chunk 0000 from each of the ten runs. Omit the range options to process all 1,000 files of the chosen sample. The manifest writer checks the uncompressed subset SHA-256 before writing a manifest. The following commands verify both the upstream archive and the local subset.

```bash
upstream=https://raw.githubusercontent.com/rahmans1/upsilon-analysis-example
commit=185c71e9a5d527a12367f5a2c5995d9347a8f871
curl -fLsS "$upstream/$commit/lists/upsilon-1M.files.txt.gz" -o /tmp/upsilon-files.txt.gz
sha256sum /tmp/upsilon-files.txt.gz
# ab2335a9b9f03f7a844ed96921e33ad4af6e7e457af186ba276558ab679a9662
gzip -cd /tmp/upsilon-files.txt.gz | awk '$2 ~ /^exclusive-Upsilon1S(-hiacc|-hidiv)?-Ditau\//' | sha256sum
gzip -cd extensions/ditau/catalogue.txt.gz | sha256sum
# Both uncompressed subsets: 9a80d47c0140834307b0260f0451fa1bb11bff13fdf3a103031804319aa21159
```

The [generator validation guide](GEN_GUIDE.md) connects this inventory to the original pre-detector HepMC3 inputs, the independent Υ→ee control and the generator-to-EDM checks.

## What the generator record establishes

The [production configuration](https://dtn2304.jlab.org:8443/jlab-osdf-ro/eic/EPIC/work/USER_TEST/upsilon-1M/exclusive-Upsilon1S-Ditau/FILE/eic_slight_Upsilon1S_9To130_ip6_ep_130x10_0/plain/run.env) for the first 9 × 130 run specifies `EBEAM=9`, `PBEAM=130`, `epic_craterlake`, `26.12.0-stable` and `PLAIN=1`. Its [chunk 0000 logs](https://dtn2304.jlab.org:8443/jlab-osdf-ro/eic/EPIC/work/USER_TEST/upsilon-1M/exclusive-Upsilon1S-Ditau/FILE/eic_slight_Upsilon1S_9To130_ip6_ep_130x10_0/plain/LOG/eic_slight_Upsilon1S_9To130_ip6_ep_130x10_0.0000.log.tar.gz) describe detector simulation and reconstruction. The sibling `backgrounds.json` is empty. In all three run-0 files the incoming generator electron has approximately 9 GeV. The `10x130` and `10x275` generator directory labels should not be used as the generated electron energy.

The SLIGHT generator record in these signal files writes both status-2 τ leptons as daughters of the same virtual photon and incident proton. The scattered electron descends from the incoming electron. The Υ itself can be absent from `MCParticles`. In run 0 chunk 0000 the median invariant mass of the two parent τ four-vectors was 9.46030 GeV at each energy. This supports the signal interpretation of these named files. A common photon–proton vertex alone cannot identify an Υ in an inclusive sample.

The HepMC input path in `runs.GPStringValues` contains `q2_0to0.01`. Generated events extend far above that value. The table below uses the incoming and scattered generator electron four-vectors to compute $Q^2=-(k-k')^2$. The filename cannot establish a phase-space cut or normalization.

| Sample | Events examined | Events with Q² > 0.01 GeV² | Maximum Q² (GeV²) |
| --- | ---: | ---: | ---: |
| 9 × 130 ep | 10,000 | 2,886 | 0.99774 |
| 9 × 275 high acceptance | 10,000 | 2,803 | 0.98618 |
| 9 × 275 high divergence | 10,000 | 2,803 | 0.98618 |

These counts use chunk 0000 from every run, selected by `--stride 100`. The two 9 × 275 optics reuse the **same hard-scattering events** in all 10,000 checked pairs. Matching by run suffix, chunk and entry, the complete generator PDG sequence (generator status ≠ 0) agrees event by event, and the largest difference in invariant ττ mass is below 2 × 10⁻¹³ GeV. The [extended identity audit](GEN_IDENTITY.md) also checks chunk 0050. Hard kinematics match in all 20,000 aligned pairs, while two events have different visible momenta among secondary K_S decay products. The afterburner changes lab momenta and the detector response can differ. Compare the optics as paired simulations. An individual projection may use the same reference luminosity for each optics scenario. Summing those two full-luminosity projections would double count exposure.

## Event weights and PID

All 30,000 inspected event headers report a scalar weight of zero and empty vector weights. Neither the run metadata, the checked production log nor the upstream catalogue provides the generated ep → e′p′Υ(1S) cross section times the Υ → ττ branching fraction, its phase-space definition, or the normalization of the underlying event weights. The existing [dielectron generator cards](https://github.com/eic/Upsilon_Sim_Cards/tree/f62965a1612fc734dbab18e141f4809740d6b234/Jul26_Campaign_Input) select `PROD_PID=553011` and describe a different final state. Count the generated ditau entries with unit weight for this study. Use these counts for channel fractions and efficiencies. An absolute yield requires the production cross section over the same phase space, the branching convention (including any forced decays), and the corresponding normalization of the generated sample. The available metadata also do not document the τ decay model or its spin treatment.

No track in the 30,000-event pilot has stored `ReconstructedChargedParticles.PDG` equal to ±13. The reconstruction log loads detector PID lookup tables for pFRICH, TOF, hpDIRC and dRICH. The [EICrecon producer registration](https://github.com/eic/EICrecon/blob/23ce21ab520021df3763e004b6828a70be8bbb29/src/global/pid_lut/pid_lut.cc) and [lookup algorithm](https://github.com/eic/EICrecon/blob/23ce21ab520021df3763e004b6828a70be8bbb29/src/algorithms/pid_lut/PIDLookup.cc) explain the stored charged-particle hypotheses. The lookup samples a response using the associated simulated particle species and the reconstructed track kinematics, with probabilities for e, π, K and p. There is no μ outcome in these tables. In this extension, the standard PID measures the performance of that parametrized detector response. The optional low-calorimeter-deposit hypothesis is a separate exploratory reconstruction with pion migration. Its efficiencies require background and muon-ID validation before use as a physics selection.
