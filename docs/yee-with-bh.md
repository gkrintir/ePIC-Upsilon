# Full Υ → e⁺e⁻ reanalysis with the Bethe–Heitler continuum

This document records the complete reanalysis of the rematched EICrecon `#3011`
exclusive $\Upsilon(1\text{S}, 2\text{S}, 3\text{S}) \to e^{+}e^{-}$ projections
with the full 4,000-file (`4,000,000`-event) public ePIC December Bethe–Heitler
(BH) dielectron continuum ($e^{-}p \to e^{-}p\,e^{+}e^{-}$, generated
$8 < M_{ee} < 14\text{ GeV}$) included across both beam energies (`9×130` and
`9×275-hiacc`) and both analysis selections (`proton-tagged` and `inclusive`).

All signal-only baseline outputs and source snapshots remain untouched for
direct side-by-side comparison. Compact full-sample BH templates are stored in
[`analysis/data/bh_full/`](../analysis/data/bh_full), deterministic numerical
outputs in [`analysis/data/bh_yee_results/`](../analysis/data/bh_yee_results/bh_continuum_summary.json),
and rendered figures in `docs/plots/*-signal-plus-bh.png`. For the generator
cross-section conventions and identical-electron assignment checks, see
[Bethe–Heitler continuum under the Υ dielectron peaks](bh-continuum.md) and
[BH generator benchmark](bh-generator-benchmark.md).

---

## 1. Full 4,000-file BH continuum scan and heavy-tailed TFoam weight audit

All `1,000` RECO RNTuple chunks (`1,000,000` generated events) per helicity
(`hminus`, `hplus`) at `9×130` and `9×275-hiacc` were processed with
[`production/bh_kinematics.py`](../production/bh_kinematics.py) and the C++17
event selector [`production/bh_full_kinematics.cpp`](../production/bh_full_kinematics.cpp)
using identical full-calorimeter Yee electron identification, central or low-$Q^2$
tagger scattered-electron tagging, $|(E - p_z)_{\text{tot}} - 18| \le 1.8\text{ GeV}$,
$W_{\gamma p} \in [20, 70]\text{ GeV}$ (`9×130`) or $[20, 100]\text{ GeV}$
(`9×275`), reconstructed $m_{e^{+}e^{-}} \in [8, 12]\text{ GeV}$, and optional
Roman Pot / OMD recoil-proton tagging ([Yee selections](selections-and-normalization.md)).

Normalized to the conditional EpIC v1.1.8 generator benchmark
($\sigma_{\text{unpol}} = 14.94 \pm 0.35\text{ pb}$ at `9×130` and
$27.27 \pm 1.21\text{ pb}$ at `9×275`, equal luminosity per helicity), the
full-sample acceptances and expected BH continuum yields in $8 \le m_{e^{+}e^{-}} \le 12\text{ GeV}$
([`bh_continuum_summary.json`](../analysis/data/bh_yee_results/bh_continuum_summary.json))
are:

| Scenario | Selection | $\mathcal{L}$ ($\text{fb}^{-1}$) | Raw selected BH events | `hminus` weighted acc. | `hplus` weighted acc. | Expected BH ($8$–$12\text{ GeV}$) | 20-file pilot BH ($8$–$12\text{ GeV}$) |
|---|---|---:|---:|---:|---:|---:|---:|
| `9×275` paper | Proton-tagged | 2.5 | 82,906 / 2,000,000 | $4.549 \pm 0.914\%$ | $3.350 \pm 0.128\%$ | $2,667.3 \pm 296.0\text{ (MC)} \pm 105.6\text{ (int)}$ | $2,752.2 \pm 116.6\text{ (MC)}$ |
| `9×130` early | Proton-tagged | 1.0 | 86,887 / 2,000,000 | $3.441 \pm 0.339\%$ | $4.135 \pm 0.302\%$ | $565.4 \pm 34.0\text{ (MC)} \pm 13.3\text{ (int)}$ | $534.8 \pm 24.5\text{ (MC)}$ |
| `9×130` high-$\mathcal{L}$ | Proton-tagged | 10.0 | 86,887 / 2,000,000 | $3.441 \pm 0.339\%$ | $4.135 \pm 0.302\%$ | $5,654.3 \pm 339.7\text{ (MC)} \pm 133.3\text{ (int)}$ | $5,348.0 \pm 244.7\text{ (MC)}$ |
| `9×275` inclusive | Inclusive | 10.0 | 209,725 / 2,000,000 | $9.395 \pm 0.882\%$ | $7.951 \pm 0.289\%$ | $23,527.8 \pm 1,202.8\text{ (MC)} \pm 982.8\text{ (int)}$ | — |
| `9×130` inclusive | Inclusive | 10.0 | 249,158 / 2,000,000 | $9.623 \pm 0.989\%$ | $10.277 \pm 0.346\%$ | $14,859.3 \pm 787.7\text{ (MC)} \pm 350.3\text{ (int)}$ | — |

### First-principles QED and HERA experimental validation of the conditional `1.0 × σ_BH` benchmark

Independent four-body Dirac-spinor QED integration ([Heller, Keil & Vanderhaeghen, *Phys. Rev. D* **104**, 073007 (2021)](https://arxiv.org/abs/2108.02088)) and explicitly labeled Berger–Diehl–Pire $\otimes$ EPA cross-checks ([*Eur. Phys. J. C* 23 (2002) 675](https://arxiv.org/abs/hep-ph/0110062)) executed via `upsilon.py background verify-qed` ([QED & HERA benchmark](bh-generator-benchmark.md#first-principles-qed-and-hera-experimental-validation), [`qed_literature_validation.json`](../analysis/data/bh_pilot/qed_literature_validation.json)) benchmark the conditional `1.0 × σ_BH` `EpIC` working rate and formally exclude a universal `0.5×` identical-electron rescaling:

- **Generator-box rate comparison and H1 elastic HERA validation:** Relative to the equal-luminosity `EpIC` benchmark rates that reach the plots ($14.94 \pm 0.35\text{ pb}$ at `9×130`; $27.27 \pm 1.21\text{ pb}$ at `9×275`), labeled four-body QED gives $14.50 \pm 0.05\text{ pb}$ (**$-2.95\%$**) at `9×130` and $24.38 \pm 0.08\text{ pb}$ (**$-10.58\%$**; $-2.89\%$ and $-10.60\%$ in acceptance-weighted pilot yields, and $-3.7\%$ relative to the alternative straight eight-seed inverse-variance `EpIC` estimator $25.319 \pm 0.278\text{ pb}$; holding proton-tagged detector acceptances fixed, replacing the per-helicity conditional `EpIC` rates with the common labeled QED rate moves the daughter-fiducial `9×275` expectation at $2.5\text{ fb}^{-1}$ from `844.4` to `755.9` events, keeping `1.0×` as a conditional generator benchmark until pre-afterburner logs are archived). On H1 elastic $ep \to e\mu^+\mu^-p$ phase space ([*Phys. Lett. B* 583 (2004) 28](https://arxiv.org/abs/hep-ex/0311015), Table 5, including `5.0–6.8 GeV` $6.85 \pm 0.40 \pm 0.95\text{ pb/GeV}$, `8.7–10.6 GeV` $1.48 \pm 0.17 \pm 0.21\text{ pb/GeV}$, `10.6–12.8 GeV` $0.78 \pm 0.13 \pm 0.11\text{ pb/GeV}$, and `12.8–15.9 GeV` $0.375 \pm 0.065 \pm 0.052\text{ pb/GeV}$), exact four-body QED gives $24.61 \pm 0.29\text{ pb}$ (`BDP ⊗ EPA` numerical approximation $24.23 \pm 0.05\text{ pb}$) vs `GRAPE v1.1` $24.6 \pm 0.3\text{ pb}$ and H1 data $25.3 \pm 1.0 \pm 3.5\text{ pb}$, with **`χ²/ndf = 0.61/5` (`p = 0.988`) for `1.0×`** versus **`χ²/ndf = 40.05/5` (`Δχ² = 39.44`, `6.28σ` exclusion) for `0.5×`**.
- **Detector-selected identical-electron Pauli antisymmetrization vs $(W_{\text{reco}}, m_{\text{reco}})$ (`1.0×`, never `0.5×`):** Evaluating $|\mathcal{M}_{12} - \mathcal{M}_{21}|^2$ with exact asymmetric-domain multiplicity (`0.5` on $\mathcal{D}_1 \cap \mathcal{D}_2$, `1.0` on $\mathcal{D}_1 \setminus \mathcal{D}_2$) across eight common-random-number four-body seeds (`8 × 100,000` points per primary stratum, with out-of-box low- and high-mass strata down to $s_{ee,\text{true}} \ge 10^{-4}\text{ GeV}^2$) through the [`production/bh_full_kinematics.cpp`](../production/bh_full_kinematics.cpp) central tracker+ECAL ($|\eta| < 3.55$, $E > 0.75\text{ GeV}$) and low-$Q^2$ tagger ($-11.8 < \eta < -5.85$, $3.25 < E < 8.55\text{ GeV}$) acceptances, `MinUpsilonDiff` pair assignment across Scenario 1 and Scenario 2 topologies, Double-Angle/JB $(W_{\text{reco}}, Q^2_{\text{reco}})$, daughter-fiducial cuts ($\min p_T > 1.8\text{ GeV}$, $|\Delta\eta| < 2.8$), and recoil-proton efficiencies (`detector_selected_pauli_vs_w_and_mass` in [`qed_literature_validation.json`](../analysis/data/bh_pilot/qed_literature_validation.json)) yields **`1.0070 ± 0.0011×`** tagged (`1.0121 ± 0.0015×` inclusive; `1.0003–1.0020×` across `20–65 GeV` and **`1.0540 ± 0.0104×`** tagged / `1.0479 ± 0.0068×` inclusive in `65–100 GeV` from the unsampled exchange diagram $+|\mathcal{M}_{21}|^2$ where swapped $Q^2_2 > 3.24\text{ GeV}^2$) at `9×275` and **`1.0106 ± 0.0007×`** tagged (`1.0168 ± 0.0010×` inclusive; `1.0868 ± 0.0056×` in `50–70 GeV`) at `9×130` for $Q^2_{\text{true}} \le 1\text{ GeV}^2$. Across the full generated $0 < Q^2_{\text{true}} \le 10\text{ GeV}^2$ range, pure quantum Fermi–Dirac interference is $< 1.2\%$ overall (`0.9961 ± 0.0013×` tagged at `9×275`, `0.9922 ± 0.0011×` at `9×130`), while unsampled in-box exchange (`1.0814×` integrated, `1.4991×` in `65–100 GeV` at `9×275`) plus out-of-box low-mass $3.24 < Q^2_{\text{true}} \le 10\text{ GeV}^2$ mis-pairing leaves $W_{\text{reco}} < 65\text{ GeV}$ (`9×275`) and $W_{\text{reco}} < 50\text{ GeV}$ (`9×130`) within `< 1.0%` (`1.0011`, `1.0072`, `1.0093`, `1.0061` across `20–65 GeV`) and `< 1.7%` of unity, and adds **`+58.2% ± 3.7%`** (`1.5820 ± 0.0373×`) tagged (**`+42.8% ± 2.8%`**, `1.4275 ± 0.0284×` inclusive) in `65–100 GeV` at `9×275` (`1.0945 ± 0.0058×` integrated tagged, `1.1159 ± 0.0077×` inclusive) and **`+69.3% ± 3.5%`** (`1.6925 ± 0.0346×`) tagged (`1.6230 ± 0.0309×` inclusive) in `50–70 GeV` at `9×130` (`1.1048 ± 0.0056×` integrated tagged, `1.1488 ± 0.0073×` inclusive). The resulting 2D $(W_{\text{reco}}, m_{\text{reco}})$ ratio matrices are propagated directly into the mass-fit shape uncertainty and $W_{\gamma p}$ / differential stress tests. Direct identical-electron HERA photoproduction data ([*JHEP* 0910 (2009) 013](https://arxiv.org/abs/0907.3627), Table 4: $\sigma(e^+e^-) = 0.68 \pm 0.04 \pm 0.03\text{ pb}$ vs `GRAPE 1.0×` $= 0.69 \pm 0.02\text{ pb}$, $\sigma(e^+e^-)/\sigma(\mu^+\mu^-) = 1.08 \pm 0.14$) independently **exclude `0.5×` at `6.57σ` (`Δχ² = 43.13`)**.
- **Executable ZEUS $\Upsilon$-window cut flow and combined `9.30σ` HERA exclusion of `0.5×`:** Replaying ZEUS's untagged quasi-elastic cuts ($9.0 \le m_{ee} \le 10.7\text{ GeV}$, $p_T > 1.5\text{ GeV}$, $|\Delta\eta| \le 1.5$, $Q^2_{\text{reco}} < 1\text{ GeV}^2$; [*Phys. Lett. B* 680 (2009) 4](https://arxiv.org/abs/0903.4205), Table 1) in executable code (`zeus_upsilon_window_cutflow_audit` in [`bh_continuum_summary.json`](../analysis/data/bh_yee_fiducial/bh_continuum_summary.json)) gives the finite-simulation ratio-estimator component yields and $B/S$ ratios below. While ZEUS dimuons ($60 < W < 130\text{ GeV}$, forward-calorimeter proton-dissociation veto before the $\sim 25\%$ p-dissociation correction) and ePIC dielectrons ($60 < W < 100\text{ GeV}$, longitudinal $E - p_z$ exclusivity) constitute an approximate cross-channel acceptance check rather than identical detectors, ZEUS's fixed candidate total $N_{\text{tot}} = 159$ anti-correlates $S = 41 \pm 13$ and $B = 159 - S = 118 \mp 13$ (putting `0.5×` in $+1.98\sigma$ tension when `lAger` is anchored to HERA $\sigma(\gamma p \to \Upsilon p)$, vs $+0.10\sigma$ for `1.0×`). Combining H1 elastic Table 5 (`6.28σ`), H1+ZEUS direct $e^+e^-$ Table 4 (`6.57σ`), and ZEUS $N_{\text{tot}} = 159$ (`1.98σ`) yields **`χ²/ndf = 0.62/7` (`p = 0.999`) for `1.0×`** and **`χ²/ndf = 87.10/7` (`Δχ² = 86.48`, `9.30σ` exclusion) for `0.5×`**:

| Dataset & executable cut flow (`9.0 – 10.7 GeV`, $\mathcal{L}_{\text{ref}} = 10\text{ fb}^{-1}$ unless noted) | $S_{\Upsilon(1\text{S}+2\text{S}+3\text{S})}$ | $B_{\text{BH}}$ (`1.0×`) | $B_{\text{BH}} / S_{\Upsilon(1\text{S}+2\text{S}+3\text{S})}$ | $B_{\text{BH}} / S_{\Upsilon(1\text{S})}$ |
|---|---:|---:|---:|---:|
| **ZEUS HERA dimuon data** (`60 < W < 130 GeV`, ZEUS cuts, $468\text{ pb}^{-1}$, $N_{\text{tot}} = 159$) | $41 \pm 13$ | $118 \mp 13$ | **$2.88$** ($118 / 41$) | **$3.93$** ($118 / 30$) |
| **ePIC `9×275` inclusive** (`1.0× σ_BH`, overlapping `60 ≤ W ≤ 100 GeV`, ZEUS cuts) | $168.8 \pm 0.5$ ($114.8\ 1\text{S}$) | $466.7 \pm 11.8$ | **$2.77 \pm 0.07$** (`2.765 ± 0.071`) | **$4.07$** |
| ePIC `9×275` inclusive (`1.0× σ_BH`, full `20 ≤ W ≤ 100 GeV`, ZEUS cuts) | $495.3 \pm 0.8$ ($317.7\ 1\text{S}$) | $1,371.3 \pm 30.8$ | $2.77 \pm 0.06$ | $4.32$ |
| ePIC `9×130` inclusive (`1.0× σ_BH`, full `20 ≤ W ≤ 70 GeV`, ZEUS cuts) | $320.4 \pm 0.5$ ($206.5\ 1\text{S}$) | $733.0 \pm 35.2$ | $2.29 \pm 0.11$ | $3.55$ |
| ePIC `9×275` proton-tagged (`1.0× σ_BH`, $2.5\text{ fb}^{-1}$, nominal $p_T > 1.8, |\Delta\eta| < 2.8$) | $122.5 \pm 0.2$ ($78.2\ 1\text{S}$) | $369.4 \pm 8.2$ | $3.01 \pm 0.07$ | $4.72$ |
| ePIC `9×130` proton-tagged (`1.0× σ_BH`, $10\text{ fb}^{-1}$, nominal $p_T > 1.8, |\Delta\eta| < 2.8$) | $197.4 \pm 0.4$ ($127.0\ 1\text{S}$) | $663.8 \pm 31.6$ | $3.36 \pm 0.16$ | $5.23$ |

### Heavy-tailed EpIC `TFoam` weight audit

Across all `4,000,000` generated events, 99.9% of selected candidates carry
moderate `TFoam` relative weights (`median = 1.000`, 99th percentile
`2.12–3.08`, 99.9th percentile `13.7–23.3`), so the central full-sample BH
yields agree with the 20-file (`80,000`-event) pilot within $3.1\%$ at `9×275`
and $5.7\%$ at `9×130`. However, $\mathcal{O}(10^{-6})$ of events populate
under-refined `TFoam` grid cells with large weights:

| Stream (`1,000` files each) | Generated $\sum w$ | Generated $\sum w^2$ | Candidate $w_{0.99}$ | Candidate $w_{0.999}$ | Max candidate $w$ | Max-weight location |
|---|---:|---:|---:|---:|---:|---|
| `9x130_hminus` | $1.5866 \times 10^6$ | $2.247 \times 10^{10}$ | 2.98 | 20.58 | 6,590.77 | Chunk `0889`, $m = 11.703\text{ GeV}$ (untagged) |
| `9x130_hplus` | $1.4690 \times 10^6$ | $7.958 \times 10^8$ | 3.08 | 23.29 | 3,917.75 | Chunk `0192`, $m = 10.493\text{ GeV}$ (tagged) |
| `9x275-hiacc_hminus` | $1.4003 \times 10^6$ | $8.299 \times 10^8$ | 2.12 | 15.85 | 13,191.35 | Chunk `0090`, $m = 10.558\text{ GeV}$ (tagged) |
| `9x275-hiacc_hplus` | $1.4361 \times 10^6$ | $2.570 \times 10^9$ | 2.27 | 13.67 | 514.96 | Chunk `0782`, $m = 8.274\text{ GeV}$ (untagged) |

None of these $w > 10^3$ outliers occurred in chunks `0000`–`0019`, which is
why the 20-file pilot plug-in $\sum w^2$ error underestimated the true
heavy-tailed `TFoam` variance. Real experimental data consist of unit-weight
Poisson counts drawn from the smooth physical BH cross section; consequently,
simultaneous mass fits to the raw MC template must weight each bin by its
combined data-plus-MC variance rather than treating single-event `TFoam` spikes
as $15\sigma$ data excesses.

---

## 2. Simultaneous 3-DSCB + continuum mass fits (8–12 GeV)

[`analysis/scripts/background/mass_fit_bh.py`](../analysis/scripts/background/mass_fit_bh.py)
fits the 80-bin ($50\text{ MeV}$) reconstructed dielectron mass spectrum
simultaneously for:

- Floating signal yields $N_{\Upsilon(1\text{S})}, N_{\Upsilon(2\text{S})}, N_{\Upsilon(3\text{S})} \ge 0$
  with single-state double-sided Crystal Ball (DSCB) tail parameters fixed to
  the full-sample rematched calibrations, plus a floating common mass offset
  $\Delta m \in [-40, +40]\text{ MeV}$ and common core-width scale
  $s_\sigma \in [0.70, 1.40]$.
- Floating continuum yield $N_{\text{bkg}} \ge 0$ and shape parameters under
  four continuum models:
  1. **`exp_quadratic` (primary)**:
     $p_{\text{bkg}}(m) \propto \exp\!\left[b_1 u + b_2 (u^2 - \tfrac{1}{3})\right]$
     with $u = (m - 10)/2 \in [-1, 1]$, capturing negative log-curvature
     ($b_2 \approx -0.10$ to $-0.19\text{ GeV}^{-2}$) from detector acceptance
     turn-on near $8.0$–$8.3\text{ GeV}$.
  2. **`exp_cubic` (curvature cross-check)**:
     $p_{\text{bkg}}(m) \propto \exp\!\left[b_1 u + b_2 (u^2 - \tfrac{1}{3}) + b_3 (u^3 - \tfrac{3}{5}u)\right]$.
  3. **`exp_linear` (single-slope cross-check)**: $b_2 = b_3 \equiv 0$.
  4. **`mc_template` (closure cross-check)**: exact MC continuum shape with
     floating normalization $N_{\text{bkg}}$.
- Two-step Bohm–Zech / Barlow–Beeston-lite per-bin variance weights
  $w_i = \mu_i / (\mu_i + \sigma_{\text{MC},i}^2)$ on the full unclipped
  1,000-file templates, with $\Delta D = 1$ asymmetric profile-likelihood
  intervals (`TWO_SIDED` or zero-bounded `LOWER_AT_ZERO`), background-shape
  systematic envelopes $\sigma_{\text{shape}}$ propagated in quadrature
  (`intervals_with_background_shape_uncertainty`), and 400 unit-weight
  Poisson pseudo-experiments requiring strict convergence and finite deviance
  on every profiled state solve ([`mass_fits_with_bh.json`](../analysis/data/bh_yee_results/mass_fits_with_bh.json)).

![Paper Figure 28 configuration with full Bethe–Heitler continuum](plots/figure28-signal-plus-bh.png)

### Nominal (`1.0 × σ_BH`) mass-fit yields vs signal-only baseline

| Scenario | Model / BH scale | True $(N_{1\text{S}}, N_{2\text{S}}, N_{3\text{S}})$ | Expected BH | Fitted $N_{1\text{S}}$ (`68%` PL) | Fitted $N_{2\text{S}}$ (`68%` PL) | Fitted $N_{3\text{S}}$ (`68%` PL) | $\sigma_{\text{core},1\text{S}}$ (MeV) |
|---|---|---|---:|---|---|---|---:|
| `9×275` tagged, $2.5\text{ fb}^{-1}$ | Signal-only baseline | $(91.6,\,27.3,\,22.7)$ | 0 | $91.8\ [82.3,\,101.9]$ | $27.1\ [21.4,\,33.6]$ | $22.7\ [17.7,\,28.5]$ | 54.4 |
| `9×275` tagged, $2.5\text{ fb}^{-1}$ | `exp_quadratic`, $1.0\times\sigma_{\text{BH}}$ | $(91.6,\,27.3,\,22.7)$ | 2,667.3 | $101.0\ [67.9,\,140.7]$ | $30.7\ [8.7,\,57.4]$ | $20.0\ [0.6,\,44.7]$ | 60.8 |
| `9×275` tagged, $2.5\text{ fb}^{-1}$ | `mc_template`, $1.0\times\sigma_{\text{BH}}$ | $(91.6,\,27.3,\,22.7)$ | 2,667.3 | $92.0\ [67.7,\,119.7]$ | $27.3\ [10.6,\,46.3]$ | $22.8\ [7.0,\,41.1]$ | 54.9 |
| `9×130` tagged, $1.0\text{ fb}^{-1}$ | Signal-only baseline | $(14.9,\,4.4,\,3.6)$ | 0 | $14.9\ [11.3,\,19.2]$ | $4.3\ [2.3,\,7.1]$ | $3.6\ [1.8,\,6.1]$ | 55.0 |
| `9×130` tagged, $1.0\text{ fb}^{-1}$ | `exp_quadratic`, $1.0\times\sigma_{\text{BH}}$ | $(14.9,\,4.4,\,3.6)$ | 565.4 | $12.7\ [4.4,\,28.1]$ | $2.1\ [0.0,\,11.1]^*$ | $6.8\ [0.0,\,16.7]^*$ | 38.8 |
| `9×130` tagged, $10.0\text{ fb}^{-1}$ | Signal-only baseline | $(148.6,\,43.8,\,35.7)$ | 0 | $149.0\ [136.9,\,161.8]$ | $43.3\ [36.1,\,51.3]$ | $35.8\ [29.4,\,42.9]$ | 55.0 |
| `9×130` tagged, $10.0\text{ fb}^{-1}$ | `exp_quadratic`, $1.0\times\sigma_{\text{BH}}$ | $(148.6,\,43.8,\,35.7)$ | 5,654.3 | $173.0\ [116.8,\,234.8]$ | $39.8\ [7.2,\,79.0]$ | $36.5\ [0.0,\,78.1]^*$ | 65.2 |
| `9×275` inclusive, $10.0\text{ fb}^{-1}$ | Signal-only baseline | $(556.6,\,166.8,\,137.9)$ | 0 | $558.1\ [534.2,\,582.6]$ | $165.1\ [150.5,\,180.4]$ | $138.1\ [125.2,\,151.9]$ | 54.7 |
| `9×275` inclusive, $10.0\text{ fb}^{-1}$ | `exp_quadratic`, $1.0\times\sigma_{\text{BH}}$ | $(556.6,\,166.8,\,137.9)$ | 23,527.8 | $552.4\ [431.9,\,688.4]$ | $144.4\ [74.7,\,222.3]$ | $99.4\ [37.4,\,169.9]$ | 59.6 |
| `9×130` inclusive, $10.0\text{ fb}^{-1}$ | Signal-only baseline | $(361.2,\,107.6,\,87.6)$ | 0 | $362.3\ [343.1,\,382.0]$ | $106.5\ [95.0,\,118.8]$ | $87.6\ [77.5,\,98.5]$ | 54.7 |
| `9×130` inclusive, $10.0\text{ fb}^{-1}$ | `exp_quadratic`, $1.0\times\sigma_{\text{BH}}$ | $(361.2,\,107.6,\,87.6)$ | 14,859.3 | $388.4\ [298.7,\,490.0]$ | $75.6\ [25.4,\,133.2]$ | $115.3\ [56.4,\,178.3]$ | 53.7 |

$^*$Zero-bounded (`LOWER_AT_ZERO`) profile-likelihood interval; all unstarred entries are `TWO_SIDED`. Per-bin BH MC errors are computed by merging selected `sumw` and `sumw2` into $50\text{ MeV}$ bins per helicity before applying the ratio-estimator variance (unified across [`project_bh.py`](../analysis/scripts/background/project_bh.py), [`run_full_yee_with_bh.py`](../analysis/scripts/background/run_full_yee_with_bh.py), and [`two_energy_bh.py`](../analysis/scripts/background/two_energy_bh.py)), and cross-checked against a Cholesky-whitened full inter-bin covariance GLS fit (`full_interbin_covariance_crosscheck` in [`mass_fits_with_bh.json`](../analysis/data/bh_yee_results/mass_fits_with_bh.json), which shifts central $\Upsilon(1\text{S})$ yields by $< 0.04\%$ on fiducial scenarios).

**Continuum shape finding:** Single-slope `exp_linear` ($b_2 \equiv 0$) bows
under the mid-mass $9.3$–$10.5\text{ GeV}$ spectrum because detector acceptance
turn-on near $8.0$–$8.3\text{ GeV}$ induces negative log-curvature
($b_2 = -0.10$ to $-0.19\text{ GeV}^{-2}$), pushing $s_\sigma$ to its upper
bound ($1.34$–$1.40$) and biasing $N_{1\text{S}}$ upward by $+30\%$ to $+50\%$
(e.g. $845.3$ vs $556.6$ in `9×275` inclusive $10\text{ fb}^{-1}$). Including
quadratic log-curvature (`exp_quadratic`) removes that large single-slope bias,
while residual continuum-shape systematics at high inclusive statistics are
quantified and propagated explicitly in Section 6.

### 400-toy finite-template-weighted Poisson pseudo-experiment validation (`exp_quadratic`, `1.0 × σ_BH`)

| Scenario | $\Upsilon(1\text{S})$ bias / SD | $\Upsilon(1\text{S})$ 68% PL coverage | $\Upsilon(2\text{S})$ bias / SD | $\Upsilon(2\text{S})$ 68% PL coverage | $\Upsilon(3\text{S})$ bias / SD | $\Upsilon(3\text{S})$ 68% PL coverage |
|---|---:|---:|---:|---:|---:|---:|
| `9×275` tagged, $2.5\text{ fb}^{-1}$ | $+0.121$ | $0.767 \pm 0.021$ | $+0.108$ | $0.733 \pm 0.022$ | $+0.089$ | $0.710 \pm 0.023$ |
| `9×130` tagged, $1.0\text{ fb}^{-1}$ | $+0.275$ | $0.760 \pm 0.021$ | $+0.292$ | $0.760 \pm 0.021$ | $+0.353$ | $0.795 \pm 0.020$ |
| `9×130` tagged, $10.0\text{ fb}^{-1}$ | $+0.169$ | $0.792 \pm 0.020$ | $+0.109$ | $0.762 \pm 0.021$ | $+0.144$ | $0.780 \pm 0.021$ |
| `9×275` inclusive, $10.0\text{ fb}^{-1}$ | $+0.115$ | $0.795 \pm 0.020$ | $+0.106$ | $0.762 \pm 0.021$ | $+0.156$ | $0.743 \pm 0.022$ |
| `9×130` inclusive, $10.0\text{ fb}^{-1}$ | $+0.155$ | $0.805 \pm 0.020$ | $+0.030$ | $0.772 \pm 0.021$ | $+0.090$ | $0.830 \pm 0.019$ |

All 400 toys use the exact same finite-template Bohm–Zech bin weights
$w_i = \sqrt{\mu_i / (\mu_i + \sigma_{\text{MC},i}^2)}$ as the central fit and
require converged, finite solutions on both the global minimum and every
fixed-yield profile (`0.0%` failed fits). On the *unfiltered* templates, large
heavy-tailed `TFoam` MC variances ($\sigma_{\text{MC},i}^2 \gtrsim \mu_i$ in
outlier bins) conservatively broaden the $\Delta D = 1$ intervals (`0.710–0.830`
coverage on unit-weight Poisson draws). Under the spike-free daughter-fiducial
selection (Section 6), smooth-continuum statistical coverage matches nominal
$0.683$ (`0.665–0.700`), while disjoint half-template swaps at high inclusive
statistics (`9×275` inclusive $10\text{ fb}^{-1}$: `76.0%` on `even → odd` vs
`54.5%` stat-only on `odd → even`) expose a lower-edge generator-cutoff
continuum-shape bias and single-split realization variance that must be included
via $\sigma_{\text{shape}}$ before quoting precision (detailed in Section 6).

---

## 3. Background-aware proton-tagged differential extraction (`pT²`, `|t|`, `W`, `y`)

[`analysis/scripts/background/differential_bh.py`](../analysis/scripts/background/differential_bh.py)
extends the reconstructed Poisson forward model of the adaptive binning and
unfolding pipeline ([Validation](validation.md)) to include both the weighted
BH continuum $B_{\text{BH}}$ and cross-state $\Upsilon(m\text{S} \neq n\text{S})$
radiative-tail contamination $B_{\text{cross}}$ inside each state's
reconstructed mass window:

$$
\mu_{\text{reco}} = R\,\theta + \mu_{\text{feed-in}} + B_{\text{BH}} + B_{\text{cross}}.
$$

Every candidate adaptive binning is re-optimized and evaluated with 400 full
$S + B_{\text{BH}} + B_{\text{cross}}$ Poisson pseudo-experiments, response
tail/shape closure tests, and coherent $\pm 5\%$ and $\pm 10\%$ BH
normalization stress shifts
([`differential_with_bh.json`](../analysis/data/bh_yee_results/differential_with_bh.json),
[`differential_with_bh_summary.csv`](../analysis/data/bh_yee_results/differential_with_bh_summary.csv)).

![Four-panel proton-tagged differential extraction with Bethe–Heitler continuum](plots/differential-signal-plus-bh.png)

### $\Upsilon(1\text{S})$ $d\sigma_{\gamma p}/dp_T^2$ slope ($0 < p_T^2 < 1\text{ GeV}^2$): `±2σ` vs `±3σ` and BH normalization sensitivity

| Run configuration | Window | BH scale | Status | Bins | $S_{1\text{S}}$ in fit | $B_{\text{BH}}$ in fit | $B_{\text{cross}}$ | Fitted $b$ ($\text{GeV}^{-2}$) | $\Delta b$ ($\pm 5\%$ BH) | $\Delta b$ ($\pm 10\%$ BH) |
|---|---|---:|---|---:|---:|---:|---:|---|---|---|
| `9×275`, $2.5\text{ fb}^{-1}$ (Paper S-only ref.) | `±3σ` | $0$ (no cross) | `PASS_CONDITIONAL` | 5 | 67.1 | 0.0 | 0.0 | $2.46^{+0.55}_{-0.53}$ | — | — |
| `9×275`, $2.5\text{ fb}^{-1}$ | `±2σ` | $1.0\times\sigma_{\text{BH}}$ | `PASS_CONDITIONAL` | 5 | 59.1 | 128.2 | 0.85 | $2.43^{+1.03}_{-0.95}$ | $-0.15 / +0.13$ | $-0.32 / +0.25$ |
| `9×275`, $2.5\text{ fb}^{-1}$ | `±3σ` | $1.0\times\sigma_{\text{BH}}$ | `PASS_CONDITIONAL` | 5 | 67.1 | 234.6 | 1.31 | $2.41^{+1.11}_{-0.98}$ | $-0.16 / +0.12$ | $-0.38 / +0.22$ |
| `9×130`, $1.0\text{ fb}^{-1}$ | `±2σ` / `±3σ` | $0.0$–$1.0\times\sigma_{\text{BH}}$ | `NO_FEASIBLE_SLOPE_BINNING` | 0 | ~10.4 | 29–45 | 0.14 | — | — | — |
| `9×130`, $10.0\text{ fb}^{-1}$ | `±3σ` | $0.0$ (with cross) | `PASS_CONDITIONAL` | 5 | 118.8 | 0.0 | 2.23 | $2.81^{+0.49}_{-0.47}$ | — | — |
| `9×130`, $10.0\text{ fb}^{-1}$ | `±2σ` | $1.0\times\sigma_{\text{BH}}$ | `PASS_CONDITIONAL` | 5 | 104.3 | 291.9 | 1.44 | $2.83^{+1.03}_{-0.95}$ | $-0.22 / +0.18$ | $-0.50 / +0.34$ |
| `9×130`, $10.0\text{ fb}^{-1}$ | `±3σ` | $1.0\times\sigma_{\text{BH}}$ | `PASS_CONDITIONAL` | 5 | 118.8 | 444.8 | 2.23 | $2.80^{+1.07}_{-0.96}$ | $-0.28 / +0.22$ | $-0.66 / +0.39$ |

### Key differential conclusions

1. **$\Upsilon(1\text{S})$ $p_T^2$ slope passes conditional validation with full BH included**
   at both `9×275` ($2.5\text{ fb}^{-1}$, $b = 2.43^{+1.03}_{-0.95}\text{ GeV}^{-2}$)
   and `9×130` ($10\text{ fb}^{-1}$, $b = 2.83^{+1.03}_{-0.95}\text{ GeV}^{-2}$).
   Central slopes agree with the signal-only baselines ($2.46$ and
   $2.81\text{ GeV}^{-2}$) to within $0.03\text{ GeV}^{-2}$, while profile
   uncertainties roughly double (`±0.54` → `±0.99 GeV⁻²`) due to Poisson
   fluctuations of the subtracted continuum.
2. **`±2σ` outperforms `±3σ` once the continuum is present.** At `9×275`
   ($1.0\times\sigma_{\text{BH}}$), widening from `±2σ` to `±3σ` adds only
   $+8.1$ signal events ($+13.6\%$) while adding $+106.4$ BH events ($+83.0\%$),
   reducing $S/(S+B)$ from $31.4\%$ to $22.1\%$, widening the statistical
   interval from $^{+1.03}_{-0.95}$ to $^{+1.11}_{-0.98}\text{ GeV}^{-2}$, and
   enlarging the $\pm 10\%$ BH-subtraction sensitivity from
   $-0.32/+0.25$ to $-0.38/+0.22\text{ GeV}^{-2}$. The same trend holds at
   `9×130` ($10\text{ fb}^{-1}$).
3. **Excited states and other differential observables (`|t|`, `W`, `y`).**
   With BH included, $\Upsilon(2\text{S})$ and $\Upsilon(3\text{S})$ $p_T^2$
   slopes either lack a feasible multi-bin grid (`±2σ` at `9×275`) or fail
   `inference.injected_slope_coverage` (`±3σ` at `9×275` and `9×130`
   $10\text{ fb}^{-1}$, where $S/B \approx 0.05$–$0.12$ causes frequent
   zero-boundary truncations), whereas in the signal-only $10\text{ fb}^{-1}$
   `9×130` baseline excited-state slopes passed conditional validation. As in
   the signal-only baseline, `|t|` via $p_T^2$ (`9×275` $b_{|t|} \approx 3.39\text{ GeV}^{-2}$,
   `NOT_VALIDATED`) and unfolded `W` and `y` spectra remain exploratory
   diagnostics (`inference.injected_spectrum_coverage`). At `9×130`
   $1\text{ fb}^{-1}$, $S_{1\text{S}} \approx 10$ events in range yields
   `NO_FEASIBLE_SLOPE_BINNING` for both signal-only and Signal+BH.

---

## 4. Inclusive `10 fb⁻¹` two-energy comparison (`9×130` vs `9×275`, AN Figs. 10–12)

[`analysis/scripts/background/two_energy_bh.py`](../analysis/scripts/background/two_energy_bh.py)
evaluates the equal-luminosity ($10\text{ fb}^{-1}$) inclusive (`no recoil-proton tag`)
two-energy comparison across the full $8$–$12\text{ GeV}$ window and inside the
state-specific `±2σ` and `±3σ` peak windows
([`two_energy_inclusive_bh.json`](../analysis/data/bh_yee_results/two_energy_inclusive_bh.json)).

![Inclusive 10 fb^-1 two-energy Signal + Bethe–Heitler comparison](plots/two-energy-signal-plus-bh.png)

| Energy ($10\text{ fb}^{-1}$ inclusive) | BH scale | Total $\Upsilon$ ($8$–$12\text{ GeV}$) | Total BH ($8$–$12\text{ GeV}$) | $\Upsilon(1\text{S})$ `±2σ` $S$ vs BH | $\Upsilon(1\text{S})$ `±2σ` $S/(S+B)$ | $\Upsilon(1\text{S})$ `±2σ` $S/\sqrt{S+B}$ | $\Upsilon(1\text{S})$ `±3σ` $S/\sqrt{S+B}$ |
|---|---:|---:|---:|---|---:|---:|---:|
| `9×130` | $1.0\times\sigma_{\text{BH}}$ | 557.0 | 14,859.3 | $261.8$ vs $874.2$ | $23.0\%$ | $7.77$ | $7.41$ |
| `9×275` | $1.0\times\sigma_{\text{BH}}$ | 861.6 | 23,527.8 | $394.1$ vs $1,364.8$ | $22.4\%$ | $9.40$ | $8.72$ |

For excited states at $10\text{ fb}^{-1}$ inclusive ($1.0\times\sigma_{\text{BH}}$, `±2σ`),
`9×130` gives $S/\sqrt{S+B} = 2.73$ (`2S`, $75.3$ vs $686.2$) and $2.28$ (`3S`,
$61.3$ vs $659.3$), increasing at `9×275` to $3.21$ (`2S`, $114.4$ vs $1,157.9$)
and $2.80$ (`3S`, $94.3$ vs $1,039.6$). Just as in proton-tagged differential
extraction, `±2σ` maximizes $S/\sqrt{S+B}$ for every state and beam energy.
Kinematically, the BH continuum peaks more sharply at low dielectron
$p_{T,e^{+}e^{-}} \approx 0.15$–$0.30\text{ GeV}$ than the photoproduced
$\Upsilon(1\text{S})$ signal ($p_{T,e^{+}e^{-}} \approx 0.40$–$0.45\text{ GeV}$),
while `9×275` extends the accessible $W_{\gamma p}$ reach from $70\text{ GeV}$
to $100\text{ GeV}$.

---

## 5. Reproducing the full Signal + Bethe–Heitler analysis

### Fast deterministic figure regeneration (from saved JSON results, no ROOT required)

```bash
python3 upsilon.py background figures
```

### Full statistical and unfolding rerun (from rematched signal workspaces and BH candidate caches)

1. Scan all 4,000 public BH RECO RNTuple files over HTTPS byte-range reads (writes
   the 8 full-sample mass templates to `analysis/data/bh_full/` and candidate
   kinematics caches to `work/bh_full_candidates/`):

```bash
for setting in 9x130 9x275-hiacc; do
  for helicity in hminus hplus; do
    python3 upsilon.py background kinematics \
      --setting "$setting" --helicity "$helicity" --workers 8 \
      --tagged-output "analysis/data/bh_full/${setting}_tagged_${helicity}.json" \
      --inclusive-output "analysis/data/bh_full/${setting}_inclusive_${helicity}.json" \
      --candidates-npz "work/bh_full_candidates/${setting}_${helicity}.npz"
  done
done
```

2. Run all four analysis stages (`projections`, simultaneous `mass` fits with
   400 toys, background-aware `differential` reoptimization with 400 toys, and
   inclusive `two-energy` comparison) and render the figures:

```bash
python3 upsilon.py background analysis \
  --tagged-workspace work/workspaces/tagged-rematch \
  --inclusive-workspace work/workspaces/inclusive-rematch \
  --diff-workers 2
python3 upsilon.py background figures
```

---

## 6. Offline daughter-fiducial treatment: spike-free Signal + BH reanalysis (no MC regeneration)

Direct inspection of `PARTONS::DDVCSProcessDMSW22` in EpIC v1.1.8 traced the
single-bin `TFoam` weight spikes (`max w = 13,191` at `9×275`, `6,591` and
`3,918` at `9×130`) to an interior massless-lepton propagator pole at rest-frame
polar angle $\theta_L \approx \theta_q \le 0.354\text{ rad}$ (or
$\pi - \theta_q \ge 2.788\text{ rad}$) inside the default generator range
`range_thetaL="0.0|pi"`. While future MC campaigns should adopt the ready-to-run
steering cards committed in
[`production/cards/bh_epic_recommended/`](../production/cards/bh_epic_recommended)
(`range_Q2Prim="56.25|196.0"` for a $7.5\text{ GeV}$ lower truth buffer,
`range_thetaL="0.40|2.74"`, `nCells=5000`, `nSamples=200`; see
[`production/cards/README.md`](../production/cards/README.md)) and confirm exact
truth-to-reconstructed angle equivalence with a generator-record migration
table, **all observed $w > 10^3$ `TFoam` outliers in the selected 4,000,000 BH
candidates are removed offline without regenerating Monte Carlo**
(`0.485 < \theta^*_{\text{coll}} < 2.656\text{ rad}$ in the collinear
pair-rest-frame proxy $\cos\theta^*_{\text{coll}} = \tanh(|\Delta\eta|/2)$) by
applying a symmetric daughter-electron kinematic selection
([`prepare_offline_fiducial_and_femc.py`](../analysis/scripts/background/prepare_offline_fiducial_and_femc.py)):

$$
\min\!\left(p_T(e^{+}),\, p_T(e^{-}_{\text{decay}})\right) > 1.8\text{ GeV}
\qquad\text{and}\qquad
\left|\eta(e^{+}) - \eta(e^{-}_{\text{decay}})\right| < 2.8.
$$

All generated event denominators (`h_EventCount`, truth histograms $T_i$, and
per-chunk `TFoam` `generated_sumw` / `generated_sumw2`) remain unchanged, while
the fiducial selection is applied identically to signal mass histograms, DSCB
shape calibrations, unfolding response matrices $A_{ji}$, cross-state
$\Upsilon(m\text{S} \neq n\text{S})$ tails, and BH templates
([`analysis/data/bh_yee_fiducial/`](../analysis/data/bh_yee_fiducial/bh_continuum_summary.json)).
For the accompanying ECAL-rematched forward calorimeter (`fEMC`) descoping study
under this selection, see [ECAL-rematched fEMC descoping with Bethe–Heitler continuum](femc-descoping.md).

![Paper Figure 28 configuration with spike-free offline daughter-fiducial Signal + BH](plots/figure28-fiducial-signal-plus-bh.png)

### Impact on BH continuum variance and signal retention

- **Observed large-weight spike elimination (`66.8×` numerator error reduction):**
  In the `9×275` proton-tagged Paper Figure 28 configuration ($2.5\text{ fb}^{-1}$),
  effective BH MC statistics jump by **`448×`** (`N_eff: 76.2 → 34,164`, with
  `w > 1000` selected outliers reduced to `0` across all four streams),
  eliminating single-bin spikes (`max / median bin = 1.55×`, uncorrelated
  bin-to-bin shape uncertainty `±4.57` events = `0.54%`). Through the exact
  ratio-estimator variance formula in [`project_bh.py`](../analysis/scripts/background/project_bh.py),
  the un-regenerated denominator $\sum_{j=1}^{N_{\text{gen}}} w_j$ contributes
  only a coherent `2.15%` overall normalization statistical uncertainty
  (`±18.2` events, a **`16.3×` reduction** from `±296.0` events and already half
  the `±37.0`-event = `4.39%` EpIC cross-section integration uncertainty).
- **Uniform `89%` $\Upsilon(1\text{S}, 2\text{S}, 3\text{S})$ signal retention
  with `67%–73%` BH suppression:** Because heavy $\Upsilon(n\text{S})$ decays
  populate central $p_{T,e} \approx M_\Upsilon / 2 \approx 4.7\text{–}5.2\text{ GeV}$
  and $|\Delta\eta_{ee}| \lesssim 2$, the cut retains **`89.2%, 89.2%, 89.3%`**
  of $\Upsilon(1\text{S}, 2\text{S}, 3\text{S})$ at `9×275` (`88.9%–89.2%` at
  `9×130`) while removing **`68.3%`** (`9×275` tagged) to **`73.0%`** (`9×130`
  tagged) of the forward/soft BH continuum, nearly tripling $S/B$:

| Scenario (offline fiducial) | True $(N_{1\text{S}}, N_{2\text{S}}, N_{3\text{S}})$ | Expected BH ($8$–$12\text{ GeV}$) | Fitted $N_{1\text{S}}$ (`68%` stat / `stat⊕shape`) | Fitted $N_{2\text{S}}$ (`68%` stat) | Fitted $N_{3\text{S}}$ (`68%` stat) | $1\text{S}$ $\sigma_{\text{shape}}$ | Smooth / 20-dir `stat⊕shape` $1\text{S}$ cov. |
|---|---|---:|---|---|---|---:|---:|
| `9×275` tagged, $2.5\text{ fb}^{-1}$ (`1.0× σ_BH`) | $(81.6,\,24.4,\,20.3)$ | $844.4 \pm 18.2\text{ (MC)} \pm 37.0\text{ (int)}$ | $78.2\ [60.8,\,97.6]$ (`[60.4, 98.0]`) | $24.3\ [12.5,\,37.9]$ | $20.5\ [9.0,\,34.0]$ | $\pm 4.0$ | $0.693$ / $0.704$ |
| `9×130` tagged, $1.0\text{ fb}^{-1}$ (`1.0× σ_BH`) | $(13.2,\,3.9,\,3.2)$ | $152.7 \pm 7.2\text{ (MC)} \pm 3.6\text{ (int)}$ | $13.2\ [6.5,\,22.0]$ (`[6.5, 22.0]`) | $4.1\ [0.0,\,10.4]^*$ | $2.8\ [0.0,\,8.7]^*$ | $\pm 0.6$ | $0.665$ / $0.740$ |
| `9×130` tagged, $10.0\text{ fb}^{-1}$ (`1.0× σ_BH`) | $(132.2,\,39.0,\,31.8)$ | $1,527.5 \pm 72.0\text{ (MC)} \pm 36.0\text{ (int)}$ | $132.0\ [107.8,\,158.6]$ (`[107.1, 159.3]`) | $40.7\ [24.3,\,59.0]$ | $28.0\ [13.1,\,44.8]$ | $\pm 5.8$ | $0.700$ / $0.706$ |
| `9×275` inclusive, $10.0\text{ fb}^{-1}$ (`1.0× σ_BH`) | $(496.1,\,148.8,\,123.1)$ | $7,848.5 \pm 165.8\text{ (MC)} \pm 342.5\text{ (int)}$ | $473.8\ [419.4,\,531.6]$ (`[411.3, 539.3]`) | $139.6\ [103.6,\,178.2]$ | $127.9\ [92.8,\,165.8]$ | $\pm 30.8$ | $0.678$ / $0.719$ |
| `9×130` inclusive, $10.0\text{ fb}^{-1}$ (`1.0× σ_BH`) | $(320.5,\,95.7,\,77.8)$ | $4,196.9 \pm 197.6\text{ (MC)} \pm 98.9\text{ (int)}$ | $320.6\ [279.8,\,364.2]$ (`[278.3, 365.7]`) | $90.5\ [63.7,\,119.5]$ | $72.7\ [47.7,\,100.0]$ | $\pm 11.4$ | $0.693$ / $0.722$ |

$^*$Zero-bounded (`LOWER_AT_ZERO`) profile-likelihood interval; note that at `9×130` $10\text{ fb}^{-1}$ (`1.0× σ_BH`), $\Upsilon(3\text{S})$ upgrades from zero-bounded (`[0.0, 78.1]*` unfiltered) to a **two-sided projected 68% interval** (`28.0 [13.1, 44.8]`, zero-yield profile deviance $\Delta D = 3.94$, $\sqrt{\Delta D} \approx 1.99\sigma$), and at `9×275` $2.5\text{ fb}^{-1}$ the relative $\Upsilon(1\text{S})$ yield error improves from $\pm 36.0\%$ to $\pm 23.5\%$ (`±24.0%` with $\sigma_{\text{shape}}$).

**Inclusive mass-fit bias investigation, background-shape uncertainty, and 20-direction split coverage (`background_shape_and_cutoff_systematics` and `independent_multisplit_coverage_audit` in [`mass_fits_with_bh.json`](../analysis/data/bh_yee_fiducial/mass_fits_with_bh.json)):**
- On the fixed parity split at `9×275` fiducial:
  - **Tagged, $2.5\text{ fb}^{-1}$:** smooth-model coverage `69.25%` (`400` trials); `even → odd` `69.5%` (`70.5%` with $\sigma_{\text{shape}}$); `odd → even` `60.5%` (`62.0%` with $\sigma_{\text{shape}}$).
  - **Inclusive, $10\text{ fb}^{-1}$:** smooth-model coverage `67.75%` (`400` trials); `even → odd` `76.0%` (`79.0%` with $\sigma_{\text{shape}}$); `odd → even` `54.5%` stat-only (fitted mean `450.69` vs `496.11` injected, `−0.921σ`, conditional 95% binomial interval `47.3%–61.5%`), rising to **`61.0%`** once $\sigma_{\text{shape}} = \pm 30.8$ events (`±30.82`) is propagated.
- **Physical root cause of the `−22.3`-event inclusive shift:**
  1. **`EpIC v1.1.8` $M_{\text{truth}} \ge 8.00\text{ GeV}$ ($Q'^2 \ge 64\text{ GeV}^2$) lower-cutoff bremsstrahlung depletion (`−19.0` of `−22.3` events):** Detector bremsstrahlung/resolution migrates BH events out of `[8.00, 8.05) GeV` below $8.00\text{ GeV}$ without upward feed-in from $M_{\text{truth}} < 8.00\text{ GeV}$, leaving `122.0 ± 4.3` BH events in `[8.00, 8.05) GeV` versus `162.4 ± 6.6` in `[8.05, 8.10) GeV`. Because $u = -0.9875$ at the lower boundary has maximum quadratic leverage, that single edge bin accounts for **`75.6%` of the `[8.00, 12.00] GeV` Asimov deviance** (`18.56 → 4.52`) and pulls $b_2$ negative, arching the continuum under $\Upsilon(1\text{S})$. Excising `[8.00, 8.10) GeV` recovers the DSCB-mapped $\Upsilon(1\text{S})$ yield to **`492.9` vs `496.1`** (`−0.65%`; `80.0` vs `81.6` at `9×275` tagged).
  2. **Single-split 500-chunk realization offset and propagated $\sigma_{\text{shape}}$:** Across `10` independent random `500/500` chunk splits (`20` directions, `1,000` pseudo-experiments), the conditional direction means on `9×275` inclusive have $\text{SD} = 14.7$ events around `476.1` (`mean bias = −20.0` events on `[8.00, 12.00] GeV`), giving unconditional stat-only coverage **`66.9%`** (per-direction range `50.0%–84.0%`). Propagating the conservative background-shape envelope $\sigma_{\text{shape}}$ (maximum shift across `[8.10, 12.00] GeV` edge-excised `exp_quadratic`, `exp_cubic`, `mc_template`, and 2D detector-Pauli mass reweighting: `±30.8` events on `9×275` inclusive `1S`, `±4.0` on `9×275` tagged `1S`, `±5.8` on `9×130` tagged $10\text{ fb}^{-1}$, `±11.4` on `9×130` inclusive $10\text{ fb}^{-1}$) raises unconditional 20-direction coverage to **`71.9% ± 1.4%`** on `9×275` inclusive (`70.4% ± 1.4%` on `9×275` tagged, `70.6%`–`74.0%` on `9×130`). Both `stat`-only and `stat ⊕ shape` intervals should be quoted whenever inclusive yields are used quantitatively.

![Spike-free proton-tagged differential extraction with offline daughter-fiducial selection](plots/differential-fiducial-signal-plus-bh.png)

### Spike-free differential unfolding and inclusive two-energy comparison

- **Sharper unfolded $\Upsilon(1\text{S})$ $p_T^2$ slopes with $4\times$–$10\times$ smaller BH-subtraction systematic:**
  Inside the `±2σ` $\Upsilon(1\text{S})$ fit region (`1.0× σ_BH`), signal now
  **exceeds** BH background at both beam energies (`S = 54.9` vs `BH = 39.9`,
  purity `57.5%` at `9×275` $2.5\text{ fb}^{-1}$; `S = 96.8` vs `BH = 81.1`,
  purity `54.1%` at `9×130` $10\text{ fb}^{-1}$). Unfolded slopes recover the
  unfiltered generator truth without bias while tightening statistical intervals
  by `21%–25%` and collapsing the $\pm 10\%$ BH-normalization stress shift by
  `4×` to `10×`:
  - `9×275`, $2.5\text{ fb}^{-1}$ (`±2σ`, $1.0\times\sigma_{\text{BH}}$):
    $b = 2.45^{+0.82}_{-0.76}\text{ GeV}^{-2}$ (`PASS_CONDITIONAL`,
    $\Delta b_{\pm 10\%\text{ BH}} = -0.08 / +0.07\text{ GeV}^{-2}$, 2D
    detector-Pauli shift $\Delta b = +0.063\text{ GeV}^{-2}$,
    $\max|\text{pull}| = 0.271\sigma$ on $p_T^2$ and $0.644\sigma$ on fixed-template $W_{\gamma p}$,
    vs $2.46^{+0.59}_{-0.56}\text{ GeV}^{-2}$ signal-only).
  - `9×130`, $10.0\text{ fb}^{-1}$ (`±2σ`, $1.0\times\sigma_{\text{BH}}$):
    $b = 2.81^{+0.77}_{-0.71}\text{ GeV}^{-2}$ (`PASS_CONDITIONAL`,
    $\Delta b_{\pm 10\%\text{ BH}} = -0.05 / +0.04\text{ GeV}^{-2}$, 2D
    detector-Pauli shift $\Delta b = +0.053\text{ GeV}^{-2}$,
    $\max|\text{pull}| = 0.219\sigma$ on $p_T^2$ and $0.883\sigma$ on fixed-template $W_{\gamma p}$,
    vs $2.80^{+0.51}_{-0.49}\text{ GeV}^{-2}$ signal-only).
- **Filtered disjoint-template $W_{\gamma p}$ extraction closure (`upsilon.py background w-fiducial-closure`):**
  [`w_fiducial_closure.py`](../analysis/scripts/background/w_fiducial_closure.py)
  ([`w_disjoint_closure.json`](../analysis/data/bh_yee_fiducial/w_disjoint_closure.json))
  enforces `YPSILON_PROTON_SELECTION=required` and splits the filtered 4,000-file
  BH sample within each helicity into disjoint 500-chunk (`even_A`) vs 500-chunk
  (`odd_B`) generator sets with strictly separate `generated_sumw`/`generated_sumw2`
  denominators alongside disjoint 50/50 training vs held-out signal splits (`A ↔ B`
  with each direction's own injected truth cross section), testing both joint
  $(W_{\text{reco}}, m_{ee})$ 3-state + sideband BH response fitting and two-step
  per-$W$-bin parametric (`exp_linear`) sideband mass fitting with Fisher
  signal-yield covariance propagated into nonnegative response unfolding:
  - **Upper $W_{\gamma p}$ bin recovery at `9×275` ($2.5\text{ fb}^{-1}$, proton-tagged):**
    In `65–100 GeV` (`±3σ` native 5-bin grid: $\sim 19.4$ signal, $9.46$ BH, and
    $0.14$ excited-state events, `67%` $\Upsilon(1\text{S})$ purity), training on
    `A` and fitting raw `B` (injected **$159.15\text{ pb}$**) gives
    **$152.53\ [111.61,\,199.23]\text{ pb}$** (joint) and
    **$152.32\ [108.37,\,196.27]\text{ pb}$** (two-step), while training on `B`
    and fitting raw `A` (injected **$159.68\text{ pb}$**) gives
    **$165.29\ [123.51,\,212.78]\text{ pb}$** (joint) and
    **$157.48\ [112.84,\,202.13]\text{ pb}$** (two-step), all within
    $0.15\,\sigma_{\text{toy}}$ of truth. Across 400 smoothed-continuum Poisson
    trials in **both** directions, $\Delta D = 1$ coverage is **`64.0% ± 2.4%`
    forward / `70.0% ± 2.3%` reverse** (joint) and **`63.5% ± 2.4%` forward /
    `68.5% ± 2.3%` reverse** (two-step) with **`0.0%` zero-boundary hits** and
    2D detector-selected Pauli $(W_{\text{reco}}, m_{\text{reco}})$ pull
    `0.10σ` / `0.15σ` (`−4.6` / `−6.8 pb` in `65–100 GeV`, max `0.29σ` across all 5 bins as per-$W$-bin floating sidebands absorb the high-$W$ exchange rate). The matching 5-bin `±2σ` grid
    (`70–100 GeV`, overlaid with explicit horizontal bin-extent bars in Panel c above)
    similarly gives $156.95$ / $172.72\text{ pb}$ (joint) and $159.42$ /
    $164.08\text{ pb}$ (two-step) vs $164.90$ / $165.65\text{ pb}$ truth
    (`64.5%` / `68.3%` joint and `65.5%` / `69.3%` two-step coverage, `0.11σ` /
    `0.09σ` Pauli pull in `70–100 GeV`).
  - **Separating daughter-fiducial cuts from the $20 \to 1,000$ file statistics update:**
    In the earlier 20-file unfiltered pilot ([`w_closure_9x275.json`](../analysis/data/bh_pilot/w_closure_9x275.json)),
    `65–100 GeV` had raw swap estimates of `31.8` / `527.5 pb` and zero-boundary
    hit rates of **`3.1%` on matched Poisson toys** and **`44.3%` under chunk
    resampling**. An equal-statistics 20-chunk (`10 even vs 10 odd` per helicity)
    filtered test (`equal_statistics_20chunk_pilot_cut_isolation` in
    [`w_disjoint_closure.json`](../analysis/data/bh_yee_fiducial/w_disjoint_closure.json))
    isolates the two effects: the daughter-fiducial cuts alone reduce Poisson
    zero-boundary hits to `0.0%` (`68.0%` / `67.5%` coverage) and tighten the
    raw 10-vs-10 chunk swap to `130.3` / `215.3 pb` (joint) and `148.2` /
    `202.2 pb` (two-step), while the $50\times$ BH sample expansion ($20 \to 1,000$
    files/helicity) provides the remaining reduction to `152.5` / `165.3 pb` and
    `152.3` / `157.5 pb`.
  - **Why all full $W_{\gamma p}$ spectra remain `CONDITIONAL_PROJECTION_NOT_VALIDATED`:**
    Even after filtering, intermediate narrow `9×275` bins (`45–55`, `55–65 GeV`)
    exhibit $0.38$–$0.49\,\sigma_{\text{stat}}$ pulls under 500-chunk `A ↔ B`
    swaps, the `9×130` `50–70 GeV` upper bin shows joint swap estimates of
    `107.06` / `140.85 pb` vs `123.31` / `122.87 pb` injected (`−0.445σ` toy
    bias, `0.72σ` joint vs `0.30σ` two-step Pauli pull), and the lowest-$W$ bin
    reaches $0.47$–$0.93\,\sigma_{\text{stat}}$ under $\exp(\pm 0.20(u^2 - \tfrac{1}{3}))$
    curvature distortions. All full $W_{\gamma p}$ (and $y$) spectra therefore
    remain explicitly labeled as conditional projections.
- **Inclusive `10 fb⁻¹` two-energy significance boost:** Inside the `±2σ`
  $\Upsilon(1\text{S})$ window (`1.0× σ_BH`), purity doubles from `23.0% → 49.1%`
  at `9×130` ($242.6$ signal vs $251.8$ BH, $S/\sqrt{S+B} = 10.91$, up from
  $7.77$) and from `22.4% → 44.2%` at `9×275` ($366.2$ signal vs $462.8$ BH,
  $S/\sqrt{S+B} = 12.72$, up from $9.40$).

![Spike-free inclusive 10 fb^-1 two-energy Signal + BH comparison](plots/two-energy-fiducial-signal-plus-bh.png)

