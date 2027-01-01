# What is in the generator inputs?

The three production archives contain afterburned HepMC3 ROOT events used as inputs to detector simulation. We scanned **all 3,000,000 entries in the 30 files corresponding to the public reconstruction catalogue**. Each setting has ten source runs numbered 0–9 and 100,000 entries per run. The archive inventories also contain runs 10–49. Those extra generator files do not correspond to runs in the [pinned public list](INPUTS.md) and are outside this validation. Two 9×275 settings reuse hard-scattering events. Keep their results separate. See the [event-identity comparison](GEN_IDENTITY.md).

## Tau and kaon vertices before detector simulation

All six million decayed taus have linked production and decay vertices with identical stored four-positions. Each of the 15,517,947 vertex objects has zero values for all four local position components. Every event also has a nonzero global collision position. Under the [HepMC3 vertex position convention](https://eic-code-browser.sdcc.bnl.gov/lxr/source/include/HepMC3/GenVertex.h#0102), an unset local position is inherited from the parent vertex or event. Shifting the event to its collision point leaves the relative tau flight zero. The archive establishes that the simulated input has no stored tau displacement, including in hadronic decays. It cannot establish whether an earlier generator or the converter omitted this information. A displaced three-prong efficiency measurement requires a sample with physical tau propagation.

All six million direct tau decays conserve four-momentum to a maximum component residual of 4.26e-14 GeV. Across 60,259 decayed $K_S^0$ particles the largest direct-decay residual is 1.42e-14 GeV. The event-level test also includes every status-1 particle, including neutrinos. Across the three settings, 9 rows exceed 1 MeV in at least one component of the incoming electron-plus-proton four-momentum minus the sum of the stable final state. The aggregate counts and largest residual for each vertex type are in [the outlier audit](gen_validation/archive_ep_closure.json). For all these outliers, the only source vertices with residuals above $10^{-9}$ GeV are the beam-electron emission vertex and the virtual-photon–proton interaction vertex. The direct tau and kaon decays do not explain the ep deviations. These tests use the energy actually stored in HepMC. Residuals from later transport of a generated $K_S^0$ must be checked separately. See the [source-to-EDM comparison](GEN_SOURCE.md) and [cascade investigation](GEN_CASCADES.md).

## Inclusive channel census

Every event has one status-2 tau of each sign and no explicit PDG 553 particle. The generated pair mass spans 9.460030–9.460570 GeV. Decay modes below follow the immediate daughters of the signed tau decay vertex. A leptonic leg requires the charged lepton, its matching signed family neutrino and the correct tau neutrino. A hadronic leg requires hadron content and the correct tau neutrino without a charged-lepton-flavour decay neutrino. Extra photons do not veto the channel. The entries are unweighted counts before cuts. They establish sample composition, and detector performance and backgrounds determine sensitivity. See [branching and shape tests](GEN_GUIDE.md) for comparison to reference physics.

| Setting | ee | eμ | eh | μμ | μh | hh | Unclassified |
|---|---:|---:|---:|---:|---:|---:|---:|
| 9×130 | 31,512 | 61,149 | 230,043 | 30,256 | 223,389 | 423,651 | 0 |
| 9×275 high acceptance | 31,098 | 61,024 | 229,744 | 30,451 | 223,604 | 424,079 | 0 |
| 9×275 high divergence | 31,098 | 61,024 | 229,744 | 30,451 | 223,604 | 424,079 | 0 |

The incoming electron and proton are uniquely identified by signed PDG and beam status. The scattered electron must originate at the incoming electron's end vertex. We compute $q=k-k'$, $Q^2=-q^2$ and $W^2=(p+q)^2$. The directory name `q2_0to0.01` is inconsistent with the observed support. Defining an analysis cut using the stored event kinematics and recovering the generator's normalization are separate steps.

| Setting | W interval (GeV) | Q² interval (GeV²) | Q² > 0.01 GeV² | Decayed K⁰S | ep residual > 1 MeV | Largest ep residual (MeV) |
|---|---:|---:|---:|---:|---:|---:|
| 9×130 | 19.2670–68.4278 | 3.8e-09–0.999254 | 287,516 | 19,855 | 1 | 1.6419 |
| 9×275 high acceptance | 19.3802–99.5040 | 2.8e-10–0.999264 | 277,503 | 20,202 | 4 | 1.9572 |
| 9×275 high divergence | 19.3802–99.5040 | 2.8e-10–0.999264 | 277,503 | 20,202 | 4 | 1.9572 |

## Provenance and reproduction

All 150 generator member names and all archive bytes were inventoried across the three compressed archives. Each archive SHA-256 was independently computed over the full compressed stream and matched the provider digest. The three results ([9×130](gen_validation/archive_9x130.json), [9×275 high acceptance](gen_validation/archive_9x275_hiacc.json), [9×275 high divergence](gen_validation/archive_9x275_hidiv.json)) report counts, extrema and run-metadata checks by setting. Original run stems are listed in the pinned public catalogue. For local checks, match the published stems with the suffix `.hepmc3.tree.root` inside the corresponding verified archive.

| Archive | Bytes | SHA-256 of compressed archive |
|---|---:|---|
| `exclusive-Upsilon1S-Ditau.tar.gz` | 3,109,661,861 | `1bdd7ff2d0072a3dffaa8bcb459122d080cb6424131a6006dadd0eb7cbe45a7d` |
| `exclusive-Upsilon1S-hiacc-Ditau.tar.gz` | 3,108,938,261 | `6c8d08f4d18b2accbe84b9edee3d7bb3354bbb17380fc0cd365480e89f8f8887` |
| `exclusive-Upsilon1S-hidiv-Ditau.tar.gz` | 3,110,781,158 | `752accee9ed13ed5bb27cd5ce3c600475fdf2d10f3685a7ed53ac3c62202c81b` |

The archived converter logs report an enabled beam afterburner, an incoming 9 GeV electron plus a 130 or 275 GeV proton, and a horizontal crossing angle of 0.025 rad. The actual beam particle identities and four-vectors support these beam settings. The run attributes on the first row of *each* file instead say 18 GeV and PDG 11 for both beams. Do not derive beam energies from those attributes or from the 10 GeV optics labels. The three archives contain converter logs, converter histograms and the afterburned HepMC3 ROOT files. They provide no earlier event records, generator card, random seed, spin configuration, or integrated cross section. Event weights and event attributes are empty in all three million rows. The first row of each file has empty run weight-name and generator-tool lists. Missing cross section and polarization information does not mean zero cross section or zero polarization.

With access to the original archive, run these commands from the repository root.

```bash
archive=/path/to/exclusive-Upsilon1S-Ditau.tar.gz
sha256sum "$archive"      # compare with the table
mkdir -p work/source
tar -xzf "$archive" -C work/source --wildcards '*_[0-9].hepmc3.tree.root'
src=work/source/exclusive-Upsilon1S-Ditau/estarlight-1.0/10x130/q2_0to0.01
python -m extensions.ditau.gen_archive "$src"/*_[0-9].hepmc3.tree.root \
  --jobs 2 --output work/archive_9x130.json
```

Repeat the census for each 275 GeV archive using its `10x275` directory and a separate output name. After producing the three census JSONs, trace the flagged vertices against the extracted generator files.

```bash
python -m extensions.ditau.gen_archive_closure work/archive_9x*.json \
  --source-root work/source --jobs 2 --output work/archive_ep_closure.json
```

The scanner accepts a subset of published original basenames within a single setting and reports coverage explicitly. To reproduce a subset with the closure checker, point it at a directory containing only the selected runs for that setting. The checker derives the allowed names from the public catalogue, recomputes all aggregate checks and rejects a mismatch before inspecting the flagged vertices. It opens the latest cycle of `hepmc3_tree`, reads every entry and validates the HepMC momentum and length units. It checks signed particle/vertex links and requires local event numbers to be unique. An optional `--local-diagnostics` output from the census contains file-specific details for investigations with access to the inputs. The public results use the default setting-level output. The public reconstruction listing provides EDM files. Access to these generator inputs is separate. No generator files are embedded in this repository.
