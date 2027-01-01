# Generator Steering Cards (`eSTARlight` Signal and `EpIC` Bethe–Heitler Continuum)

This directory contains the generator steering cards for exclusive
$\Upsilon(1\text{S}, 2\text{S}, 3\text{S}) \to e^{+}e^{-}$ signal production and
elastic Bethe–Heitler ($e^{-}p \to e^{-}p\,e^{+}e^{-}$) dielectron continuum
production at `9×130 GeV` and `9×275 GeV`.

---

## 1. `eSTARlight` Signal Steering Cards (`26.07.1` July Campaign)

Preserved byte-exact from
[`eic/Upsilon_Sim_Cards/Jul26_Campaign_Input`](https://github.com/eic/Upsilon_Sim_Cards/tree/f62965a1612fc734dbab18e141f4809740d6b234/Jul26_Campaign_Input)
(SHA-256 digests verified by [`production/sources.json`](../sources.json)):

- [`slight_Upsilon1S_9To130.in`](slight_Upsilon1S_9To130.in), [`slight_Upsilon1S_9To275.in`](slight_Upsilon1S_9To275.in)
- [`slight_Upsilon2S_9To130.in`](slight_Upsilon2S_9To130.in), [`slight_Upsilon2S_9To275.in`](slight_Upsilon2S_9To275.in)
- [`slight_Upsilon3S_9To130.in`](slight_Upsilon3S_9To130.in), [`slight_Upsilon3S_9To275.in`](slight_Upsilon3S_9To275.in)

---

## 2. `EpIC v1.1.8` Bethe–Heitler Continuum XML Steering Cards

Derived from the public `EpIC v1.1.8` (`PARTONS 5.0.0`, `DDVCSProcessDMSW22`,
`subprocess_type="BH"`) templates in
[`eic/DDVCSdataset@59bcfea`](https://github.com/eic/DDVCSdataset/tree/59bcfea10c5974b2e6dbb0466056051e81c0cf17/scenarios);
see [`docs/bh-generator-benchmark.md`](../../docs/bh-generator-benchmark.md) for
the same-species guard patch in `DDVCSKinematicModule.cpp` and cross-section
benchmarks.

### A. `bh_epic_26.12.0/` — December `26.12.0` Campaign Steering (As-Produced Physics & `TFoam` Setup)

Recreates the physics and `TFoam` sampling configuration of the public
4,000-file (`4,000,000`-event) `ddvcs-ee-bh-1M` campaign (`range_Q2Prim="64.0|196.0"`,
$8.0 \le M_{ee,\text{true}} \le 14.0\text{ GeV}$):

- [`bh_epic_26.12.0/9x130_ddvcs_ee_bhonly_hminus.xml`](bh_epic_26.12.0/9x130_ddvcs_ee_bhonly_hminus.xml)
- [`bh_epic_26.12.0/9x130_ddvcs_ee_bhonly_hplus.xml`](bh_epic_26.12.0/9x130_ddvcs_ee_bhonly_hplus.xml)
- [`bh_epic_26.12.0/9x275_ddvcs_ee_bhonly_hminus.xml`](bh_epic_26.12.0/9x275_ddvcs_ee_bhonly_hminus.xml)
- [`bh_epic_26.12.0/9x275_ddvcs_ee_bhonly_hplus.xml`](bh_epic_26.12.0/9x275_ddvcs_ee_bhonly_hplus.xml)

### B. `bh_epic_recommended/` — Recommended Next-Campaign Steering (Spike-Free & Edge-Buffered)

Incorporates all four production improvements motivated by the `TFoam` outlier
and lower-cutoff mass-fit audits:

- [`bh_epic_recommended/9x130_ddvcs_ee_bhonly_hminus.xml`](bh_epic_recommended/9x130_ddvcs_ee_bhonly_hminus.xml)
- [`bh_epic_recommended/9x130_ddvcs_ee_bhonly_hplus.xml`](bh_epic_recommended/9x130_ddvcs_ee_bhonly_hplus.xml)
- [`bh_epic_recommended/9x275_ddvcs_ee_bhonly_hminus.xml`](bh_epic_recommended/9x275_ddvcs_ee_bhonly_hminus.xml)
- [`bh_epic_recommended/9x275_ddvcs_ee_bhonly_hplus.xml`](bh_epic_recommended/9x275_ddvcs_ee_bhonly_hplus.xml)

| `EpIC` XML `<param>` | `bh_epic_26.12.0` (`26.12.0` campaign) | `bh_epic_recommended` (next campaign) | Rationale |
|---|---|---|---|
| `range_Q2Prim` ($\text{GeV}^2$) | `"64.0\|196.0"` ($8.0\text{–}14.0\text{ GeV}$) | **`"56.25\|196.0"`** ($7.5\text{–}14.0\text{ GeV}$) | Adds a $0.5\text{ GeV}$ ($\sim 9\sigma_{\text{core}}$) lower truth buffer so $m_{\text{reco}} \in [8.0, 12.0]\text{ GeV}$ has no lower-edge bremsstrahlung/resolution depletion |
| `range_thetaL` ($\text{rad}$) | `"0.031416\|3.110177"` ($\approx [0, \pi]$) | **`"0.40\|2.74"`** | Excludes interior massless-lepton propagator poles ($\theta_L \approx \theta_q$) causing $w > 10^3$ `TFoam` weight spikes |
| `nCells` | `"1000"` | **`"5000"`** | Finer 8D `TFoam` grid cell adaptation |
| `nSamples` | `"100"` | **`"200"`** | Reduces per-cell weight variance during `TFoam` exploration |
| `hadron_polarisation` | `"0.\|0.\|0."` | `"0.\|0.\|0."` | Clean unpolarized proton beam specification |

---

## 3. `26.12.1` $\Upsilon(1\text{S}, 2\text{S}, 3\text{S}) \to \tau^{+}\tau^{-}$ Feed-In & Background Steering Cards (`ditau_backgrounds_26.12.1/`)

Deterministic `eSTARlight`, `CepGen` (`LPAIR` + `Pythia 8.316`), and `Pythia 8.316` steering cards for the `ePIC 26.12.1` (`npsim` + `eicrecon` `ROOT::RNTuple`) $\Upsilon \to \tau^{+}\tau^{-}$ background and dilepton feed-in campaign (`39` cards covering $\Upsilon(1\text{S}, 2\text{S}, 3\text{S}) \to \mu^{+}\mu^{-}$, irreducible $ep \to e'p'\gamma^{*}\gamma^{*} \to e'p'\tau^{+}\tau^{-}$, coherent $\rho^{0}, \omega, \phi, J/\psi, \psi(2\text{S})$, intact-proton diffractive & inclusive multi-pion photoproduction, and low-$Q^{2}$ NC DIS at `9×130 GeV` and `9×275 GeV`):

- Card index and phase-space notes: [`ditau_backgrounds_26.12.1/README.md`](ditau_backgrounds_26.12.1/README.md)
- Pilot runner, `26.12.0` OSDF $ee \to \tau\tau(ee, eh)$ feed-in quantification, and `26.12.1` RNTuple validation benchmarks: [`docs/ditau-background-pilots.md`](../../docs/ditau-background-pilots.md)
