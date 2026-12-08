# Generator-wide four-momentum flow

This check starts from all generator-status-1 particles in each of the 60 audited detector files. It uses no decay classifier, PID, tag acceptance or reconstructed object. It measures two distinct quantities.

1. At the electron and hadron vertices, compute the outgoing minus incoming four-vector using the stored virtual photon. For its virtuality, compare the signed stored mass squared with the momentum transfer from the two electrons.
2. Across the whole event, subtract **all stable visible particles** from the incoming electron and proton. Compare this missing four-vector with the sum of **all stable neutrinos**, including any from secondary decays. The independent ancestry check asks whether each neutrino belongs to exactly one signed tau and whether any stable particle outside the two tau trees differs from the beam recoils.

The 9×275 entries correspond to paired optics settings. Keep them separate. The table gives the largest absolute component of each four-vector difference. The first two columns with residuals give maxima across events. The last three summarize the global missing-minus-neutrino residual.

| Beam and optics | Events | Max e vertex [MeV] | Max γ*p vertex [MeV] | Median global [MeV] | Max global [MeV] | Global above 1 MeV |
|---|---:|---:|---:|---:|---:|---:|
| 9×130 | 20,000 | 0.077 | 0.284 | 0.302 | 0.361 | 0 |
| 9×275 high acceptance | 20,000 | 0.067 | 0.600 | 0.619 | 60.933 | 1 |
| 9×275 high divergence | 20,000 | 0.067 | 0.600 | 0.619 | 78.483 | 1 |

Every inspected neutrino has a unique tau ancestor. In every event the only stable products outside the two tau trees are the scattered electron and recoil proton. Small nonzero residuals occur even when individual cuts pass. The [two large stable-descendant residuals](GEN_CASCADES.md) coincide with the neutral-kaon cascades already identified independently.

### Stored and electron-method photon virtuality

The comparison uses $Q^2_{e}=-(k-k′)^2$ and $Q^2_{\rm stored}=-m_{\gamma^*}|m_{\gamma^*}|$. These definitions can differ when the stored vertex momenta have small component residuals. The numbers below give absolute differences in GeV². They should be checked before placing cuts on a generator photon mass alone.

| Beam and optics | 95th percentile | Maximum | Events that switch sides at 0.01 GeV² |
|---|---:|---:|---:|
| 9×130 | 2.04e-06 | 0.0021011 | 0 |
| 9×275 high acceptance | 1.86e-06 | 0.0017191 | 0 |
| 9×275 high divergence | 1.86e-06 | 0.0017191 | 0 |

This is a generator bookkeeping test. It supplies no independent test of neutrino detection, tau spin or the physical lifetime. Reconstructed double-tag and particle-flow estimates also include detector losses and resolution, as shown in the [invisible-system comparison](pilot/invisible.md).

### Reproduce

The [numerical result](pilot/gen_flow.json) contains event counts, thresholds and residual summaries for each beam and optics setting. The command verifies inputs against the generator audit and its companion input inventory and writes only aggregate statistics. Run it from the repository root.

```bash
python -m extensions.ditau.gen_flow --audit extensions/ditau/gen_validation/audit.json.gz \
  --cache /path/to/detector/file/cache --jobs 4 --out work/ditau/gen_flow.json
```
