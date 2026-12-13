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

### First-principles QED and HERA experimental validation of `1.0 × σ_BH`

Independent four-body Dirac-spinor QED integration ([Heller, Keil & Vanderhaeghen, *Phys. Rev. D* 103, 036009 (2021)](https://arxiv.org/abs/2108.02088)) and Berger–Diehl–Pire $\otimes$ EPA cross-checks ([*Eur. Phys. J. C* 23 (2002) 675](https://arxiv.org/abs/hep-ph/0110062)) executed via `upsilon.py background verify-qed` ([QED & HERA benchmark](bh-generator-benchmark.md#first-principles-qed-and-hera-experimental-validation), [`qed_literature_validation.json`](../analysis/data/bh_pilot/qed_literature_validation.json)) establish the `1.0 × σ_BH` normalization and rule out a `0.5×` identical-electron rescaling:

- **Absolute cross-section check anchored on H1 elastic HERA data:** The QED integrator reproduces H1 elastic $ep \to e\mu^+\mu^-p$ measurements ([*Phys. Lett. B* 583 (2004) 28](https://arxiv.org/abs/hep-ex/0311015), Table 5: $24.23 \pm 0.05\text{ pb}$ vs `GRAPE v1.1` $24.6 \pm 0.3\text{ pb}$ and H1 data $25.3 \pm 1.0 \pm 3.5\text{ pb}$ for $M > 5\text{ GeV}$, and $1.55 \pm 0.02$ vs $1.48 \pm 0.17 \pm 0.21\text{ pb/GeV}$ in the `8.7–10.6 GeV` $\Upsilon$ window) and matches the `EpIC` high-mass benchmark within `3.0%–3.7%` ($14.50 \pm 0.05\text{ pb}$ vs $14.94 \pm 0.35\text{ pb}$ at `9×130`; $24.38 \pm 0.08\text{ pb}$ vs the eight-seed inverse-variance `EpIC` mean $25.32 \pm 0.31\text{ pb}$ at `9×275`).
- **Identical-electron Pauli antisymmetrization (`1.0×`, not `0.5×`):** Integrating $\frac{1}{2!}|\mathcal{M}_{\text{dir}} - \mathcal{M}_{\text{ex}}|^2$ over unordered central dielectron acceptance ($8 \le M_{ee} \le 12\text{ GeV}$, $\min p_{T,e} > 1.8\text{ GeV}$, $|\Delta\eta_{ee}| < 2.8$, where kinematic overlap $\mathcal{B}_1^{\text{fid}} \cap \mathcal{B}_2^{\text{fid}} < 0.01\%$) gives **`1.0027×`** (`9×130`) and **`1.0020×`** (`9×275`) for $Q^2 < 0.05\text{ GeV}^2$, and **`1.038–1.042×`** / **`1.033–1.048×`** for $Q^2 < 1\text{ GeV}^2$, consistent with combined H1+ZEUS photoproduction data ([*JHEP* 0910 (2009) 013](https://arxiv.org/abs/0907.3627), Table 4: $\sigma(e^+e^-) = 0.68 \pm 0.04 \pm 0.03\text{ pb}$ vs $\sigma(\mu^+\mu^-) = 0.63 \pm 0.05 \pm 0.06\text{ pb}$, `GRAPE` $= 0.69 \pm 0.02\text{ pb}$).
- **Apples-to-apples $B_{\text{BH}} / S_\Upsilon$ agreement with ZEUS HERA data:** Applying ZEUS's exact selection ($9.0 \le M \le 10.7\text{ GeV}$, $p_T > 1.5\text{ GeV}$, $|\Delta\eta| \le 1.5$, $Q^2 < 1\text{ GeV}^2$, untagged proton; [*Phys. Lett. B* 680 (2009) 4](https://arxiv.org/abs/0903.4205), Table 1) to our 4M BH candidates and 6.78M rematched $\Upsilon$ tuples reproduces the HERA background-to-signal ratio within `4%`:

| Dataset & selection (`9.0 – 10.7 GeV`) | $B_{\text{BH}} / S_{\Upsilon(1\text{S}+2\text{S}+3\text{S})}$ | $B_{\text{BH}} / S_{\Upsilon(1\text{S})}$ |
|---|---:|---:|
| **ZEUS HERA data** (`60 < W < 130 GeV`, ZEUS cuts, $468\text{ pb}^{-1}$) | **$2.88 \pm 0.94$** ($118 / 41$) | **$3.93 \pm 1.22$** ($118 / 30$) |
| **ePIC `9×275` inclusive** (`1.0× σ_BH`, overlapping `60 < W < 100 GeV`, exact ZEUS cuts) | **$2.77$** | **$4.07$** |
| ePIC `9×275` inclusive (`1.0× σ_BH`, full `20 < W < 100 GeV`, exact ZEUS cuts) | $2.77$ | $4.32$ |
| ePIC `9×130` inclusive (`1.0× σ_BH`, full `20 < W < 70 GeV`, exact ZEUS cuts) | $2.29$ | $3.56$ |
| ePIC `9×275` proton-tagged (`1.0× σ_BH`, nominal daughter-fiducial $p_T > 1.8, |\Delta\eta| < 2.8$) | $3.01$ | $4.72$ |
| ePIC `9×130` proton-tagged (`1.0× σ_BH`, nominal daughter-fiducial $p_T > 1.8, |\Delta\eta| < 2.8$) | $3.36$ | $5.23$ |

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
  three continuum models:
  1. **`exp_quadratic` (primary)**:
     $p_{\text{bkg}}(m) \propto \exp\!\left[b_1 (m - 10) + b_2 (m - 10)^2\right]$,
     which captures the negative log-curvature ($b_2 \approx -0.10$ to $-0.19\text{ GeV}^{-2}$)
     induced by detector acceptance turn-on near $8.0$–$8.3\text{ GeV}$.
  2. **`exp_linear` (shape cross-check)**: single-slope exponential ($b_2 \equiv 0$).
  3. **`mc_template` (closure cross-check)**: exact MC continuum shape with
     floating normalization $N_{\text{bkg}}$.
- Two-step Bohm–Zech / Barlow–Beeston-lite per-bin variance weights
  $w_i = \mu_i / (\mu_i + \sigma_{\text{MC},i}^2)$ on the full unclipped
  1,000-file templates, with $\Delta D = 1$ asymmetric profile-likelihood
  intervals (`TWO_SIDED` or zero-bounded `LOWER_AT_ZERO`) and 400 unit-weight
  Poisson pseudo-experiments drawn from the smooth continuum expectation
  ([`mass_fits_with_bh.json`](../analysis/data/bh_yee_results/mass_fits_with_bh.json)).

![Paper Figure 28 configuration with full Bethe–Heitler continuum](plots/figure28-signal-plus-bh.png)

### Nominal (`1.0 × σ_BH`) mass-fit yields vs signal-only baseline

| Scenario | Model / BH scale | True $(N_{1\text{S}}, N_{2\text{S}}, N_{3\text{S}})$ | Expected BH | Fitted $N_{1\text{S}}$ (`68%` PL) | Fitted $N_{2\text{S}}$ (`68%` PL) | Fitted $N_{3\text{S}}$ (`68%` PL) | $\sigma_{\text{core},1\text{S}}$ (MeV) |
|---|---|---|---:|---|---|---|---:|
| `9×275` tagged, $2.5\text{ fb}^{-1}$ | Signal-only baseline | $(91.6,\,27.3,\,22.7)$ | 0 | $91.8\ [82.3,\,101.9]$ | $27.1\ [21.4,\,33.6]$ | $22.7\ [17.7,\,28.5]$ | 54.4 |
| `9×275` tagged, $2.5\text{ fb}^{-1}$ | `exp_quadratic`, $1.0\times\sigma_{\text{BH}}$ | $(91.6,\,27.3,\,22.7)$ | 2,667.3 | $101.0\ [67.9,\,140.6]$ | $30.6\ [8.8,\,57.3]$ | $20.0\ [0.6,\,44.6]$ | 60.7 |
| `9×275` tagged, $2.5\text{ fb}^{-1}$ | `mc_template`, $1.0\times\sigma_{\text{BH}}$ | $(91.6,\,27.3,\,22.7)$ | 2,667.3 | $92.0\ [67.7,\,119.7]$ | $27.3\ [10.6,\,46.3]$ | $22.8\ [7.0,\,41.1]$ | 54.9 |
| `9×130` tagged, $1.0\text{ fb}^{-1}$ | Signal-only baseline | $(14.9,\,4.4,\,3.6)$ | 0 | $14.9\ [11.3,\,19.2]$ | $4.3\ [2.3,\,7.1]$ | $3.6\ [1.8,\,6.1]$ | 55.0 |
| `9×130` tagged, $1.0\text{ fb}^{-1}$ | `exp_quadratic`, $1.0\times\sigma_{\text{BH}}$ | $(14.9,\,4.4,\,3.6)$ | 565.4 | $12.6\ [4.5,\,28.1]$ | $2.1\ [0.0,\,11.0]^*$ | $6.8\ [0.0,\,16.7]^*$ | 38.9 |
| `9×130` tagged, $10.0\text{ fb}^{-1}$ | Signal-only baseline | $(148.6,\,43.8,\,35.7)$ | 0 | $149.0\ [136.9,\,161.8]$ | $43.3\ [36.1,\,51.3]$ | $35.8\ [29.4,\,42.9]$ | 55.0 |
| `9×130` tagged, $10.0\text{ fb}^{-1}$ | `exp_quadratic`, $1.0\times\sigma_{\text{BH}}$ | $(148.6,\,43.8,\,35.7)$ | 5,654.3 | $173.2\ [118.1,\,233.5]$ | $39.8\ [7.8,\,78.3]$ | $35.5\ [0.0,\,76.3]^*$ | 65.8 |
| `9×275` inclusive, $10.0\text{ fb}^{-1}$ | Signal-only baseline | $(556.6,\,166.8,\,137.9)$ | 0 | $558.1\ [534.2,\,582.6]$ | $165.1\ [150.5,\,180.4]$ | $138.1\ [125.2,\,151.9]$ | 54.7 |
| `9×275` inclusive, $10.0\text{ fb}^{-1}$ | `exp_quadratic`, $1.0\times\sigma_{\text{BH}}$ | $(556.6,\,166.8,\,137.9)$ | 23,527.8 | $549.3\ [431.2,\,681.9]$ | $142.9\ [74.6,\,218.8]$ | $98.3\ [37.6,\,167.1]$ | 59.4 |
| `9×130` inclusive, $10.0\text{ fb}^{-1}$ | Signal-only baseline | $(361.2,\,107.6,\,87.6)$ | 0 | $362.3\ [343.1,\,382.0]$ | $106.5\ [95.0,\,118.8]$ | $87.6\ [77.5,\,98.5]$ | 54.7 |
| `9×130` inclusive, $10.0\text{ fb}^{-1}$ | `exp_quadratic`, $1.0\times\sigma_{\text{BH}}$ | $(361.2,\,107.6,\,87.6)$ | 14,859.3 | $388.1\ [303.1,\,483.7]$ | $75.1\ [27.5,\,129.5]$ | $112.8\ [56.2,\,172.9]$ | 54.0 |

$^*$Zero-bounded (`LOWER_AT_ZERO`) profile-likelihood interval; all unstarred entries are `TWO_SIDED`.

**Continuum shape finding:** Single-slope `exp_linear` ($b_2 \equiv 0$) bows
under the mid-mass $9.3$–$10.5\text{ GeV}$ spectrum because detector acceptance
turn-on near $8.0$–$8.3\text{ GeV}$ induces negative log-curvature
($b_2 = -0.10$ to $-0.19\text{ GeV}^{-2}$), pushing $s_\sigma$ to its upper
bound ($1.34$–$1.40$) and biasing $N_{1\text{S}}$ upward by $+30\%$ to $+50\%$
(e.g. $845.3$ vs $556.6$ in `9×275` inclusive $10\text{ fb}^{-1}$, deviance
$81.1$ vs $57.5$). Including quadratic log-curvature (`exp_quadratic`) removes
this bias across all five scenarios.

### 400-toy unit-weight Poisson pseudo-experiment validation (`exp_quadratic`, `1.0 × σ_BH`)

| Scenario | $\Upsilon(1\text{S})$ bias / SD | $\Upsilon(1\text{S})$ 68% PL coverage | $\Upsilon(2\text{S})$ bias / SD | $\Upsilon(2\text{S})$ 68% PL coverage | $\Upsilon(3\text{S})$ bias / SD | $\Upsilon(3\text{S})$ 68% PL coverage |
|---|---:|---:|---:|---:|---:|---:|
| `9×275` tagged, $2.5\text{ fb}^{-1}$ | $+0.080$ | $0.723 \pm 0.022$ | $+0.119$ | $0.715 \pm 0.023$ | $+0.080$ | $0.690 \pm 0.023$ |
| `9×130` tagged, $1.0\text{ fb}^{-1}$ | $+0.303$ | $0.738 \pm 0.022$ | $+0.289$ | $0.725 \pm 0.022$ | $+0.330$ | $0.743 \pm 0.022$ |
| `9×130` tagged, $10.0\text{ fb}^{-1}$ | $+0.147$ | $0.705 \pm 0.023$ | $+0.039$ | $0.688 \pm 0.023$ | $+0.105$ | $0.698 \pm 0.023$ |
| `9×275` inclusive, $10.0\text{ fb}^{-1}$ | $+0.063$ | $0.655 \pm 0.024$ | $-0.001$ | $0.660 \pm 0.024$ | $+0.083$ | $0.690 \pm 0.023$ |
| `9×130` inclusive, $10.0\text{ fb}^{-1}$ | $+0.069$ | $0.728 \pm 0.022$ | $+0.110$ | $0.735 \pm 0.022$ | $+0.148$ | $0.645 \pm 0.024$ |

All 400 toys converge (`0.0%` failed fits) with profile-likelihood coverage
consistent with the nominal $0.683$ target and $|\text{bias}|/\text{SD} \le 0.15$
at every $2.5$ and $10\text{ fb}^{-1}$ working point.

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
      --tagged-template "analysis/data/bh_full/${setting}_tagged_${helicity}.json" \
      --inclusive-template "analysis/data/bh_full/${setting}_inclusive_${helicity}.json" \
      --candidates-out "work/bh_full_candidates/${setting}_${helicity}.npz"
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
`range_thetaL="0.0|pi"`. While future MC campaigns should restrict the generator
steering card to `range_thetaL="0.40|2.74"` with `nCells=5000, nSamples=200`,
**100% of this collinear pole region can be excised offline on the existing
4,000,000 BH events and 6,780,600 rematched signal events without regenerating
Monte Carlo** by applying a symmetric daughter-electron kinematic selection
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

- **100% bin-to-bin spike elimination (`66.8×` numerator error reduction):**
  In the `9×275` proton-tagged Paper Figure 28 configuration ($2.5\text{ fb}^{-1}$),
  effective BH MC statistics jump by **`448×`** (`N_eff: 76.2 → 34,164`),
  eliminating every single-bin spike (`max / median bin = 1.55×`, uncorrelated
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

| Scenario (offline fiducial) | True $(N_{1\text{S}}, N_{2\text{S}}, N_{3\text{S}})$ | Expected BH ($8$–$12\text{ GeV}$) | Fitted $N_{1\text{S}}$ (`68%` PL) | Fitted $N_{2\text{S}}$ (`68%` PL) | Fitted $N_{3\text{S}}$ (`68%` PL) | $\sigma_{\text{core},1\text{S}}$ (MeV) | 400-toy $1\text{S}$ coverage |
|---|---|---:|---|---|---|---:|---:|
| `9×275` tagged, $2.5\text{ fb}^{-1}$ (`1.0× σ_BH`) | $(81.6,\,24.4,\,20.3)$ | $844.4 \pm 18.2\text{ (MC)} \pm 37.0\text{ (int)}$ | $78.2\ [60.8,\,97.5]$ | $24.3\ [12.5,\,37.9]$ | $20.5\ [9.0,\,34.0]$ | 50.4 | $0.693 \pm 0.023$ |
| `9×130` tagged, $1.0\text{ fb}^{-1}$ (`1.0× σ_BH`) | $(13.2,\,3.9,\,3.2)$ | $152.7 \pm 7.2\text{ (MC)} \pm 3.6\text{ (int)}$ | $13.2\ [6.6,\,22.0]$ | $4.1\ [0.0,\,10.4]^*$ | $2.8\ [0.0,\,8.7]^*$ | 54.1 | $0.670 \pm 0.024$ |
| `9×130` tagged, $10.0\text{ fb}^{-1}$ (`1.0× σ_BH`) | $(132.2,\,39.0,\,31.8)$ | $1,527.5 \pm 72.0\text{ (MC)} \pm 36.0\text{ (int)}$ | $131.9\ [107.8,\,158.3]$ | $40.6\ [24.4,\,58.8]$ | $28.0\ [13.2,\,44.6]$ | 54.1 | $0.700 \pm 0.023$ |
| `9×275` inclusive, $10.0\text{ fb}^{-1}$ (`1.0× σ_BH`) | $(496.1,\,148.8,\,123.1)$ | $7,848.5 \pm 165.8\text{ (MC)} \pm 342.5\text{ (int)}$ | $473.7\ [419.6,\,531.0]$ | $139.5\ [103.7,\,177.8]$ | $127.8\ [93.0,\,165.5]$ | 51.3 | $0.700 \pm 0.023$ |
| `9×130` inclusive, $10.0\text{ fb}^{-1}$ (`1.0× σ_BH`) | $(320.5,\,95.7,\,77.8)$ | $4,196.9 \pm 197.6\text{ (MC)} \pm 98.9\text{ (int)}$ | $320.1\ [280.1,\,362.8]$ | $90.2\ [64.0,\,118.6]$ | $72.5\ [48.0,\,99.2]$ | 54.2 | $0.670 \pm 0.024$ |

$^*$Zero-bounded (`LOWER_AT_ZERO`) profile-likelihood interval; note that at `9×130` $10\text{ fb}^{-1}$ (`1.0× σ_BH`), $\Upsilon(3\text{S})$ upgrades from zero-bounded (`[0.0, 76.3]*` unfiltered) to a clean two-sided observation (`28.0 [13.2, 44.6]`), and at `9×275` $2.5\text{ fb}^{-1}$ the relative $\Upsilon(1\text{S})$ yield error improves from $\pm 36.0\%$ to $\pm 23.5\%$.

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
    $\Delta b_{\pm 10\%\text{ BH}} = -0.08 / +0.07\text{ GeV}^{-2}$, vs
    $2.46^{+0.59}_{-0.56}\text{ GeV}^{-2}$ signal-only).
  - `9×130`, $10.0\text{ fb}^{-1}$ (`±2σ`, $1.0\times\sigma_{\text{BH}}$):
    $b = 2.81^{+0.77}_{-0.71}\text{ GeV}^{-2}$ (`PASS_CONDITIONAL`,
    $\Delta b_{\pm 10\%\text{ BH}} = -0.05 / +0.04\text{ GeV}^{-2}$, vs
    $2.80^{+0.51}_{-0.49}\text{ GeV}^{-2}$ signal-only).
- **Inclusive `10 fb⁻¹` two-energy significance boost:** Inside the `±2σ`
  $\Upsilon(1\text{S})$ window (`1.0× σ_BH`), purity doubles from `23.0% → 49.1%`
  at `9×130` ($242.6$ signal vs $251.8$ BH, $S/\sqrt{S+B} = 10.91$, up from
  $7.77$) and from `22.4% → 44.2%` at `9×275` ($366.2$ signal vs $462.8$ BH,
  $S/\sqrt{S+B} = 12.72$, up from $9.40$).

![Spike-free inclusive 10 fb^-1 two-energy Signal + BH comparison](plots/two-energy-fiducial-signal-plus-bh.png)

