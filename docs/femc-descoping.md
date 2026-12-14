# ECAL-rematched fEMC descoping study with the Bethe–Heitler continuum

This document records the complete reassessment of forward electromagnetic
calorimeter (`fEMC`, `EcalEndcapP`) descoping options for exclusive
$\Upsilon(1\text{S}, 2\text{S}, 3\text{S}) \to e^{+}e^{-}$ in ePIC across all
four candidate geometries — **`nominal`**, **`remove_outer`**
($1.38 \le \eta_{\text{cl}} < 1.68$), **`half_plane`** ($x > 0$ or $y < 0$
contiguous $180^\circ$ endcap), and **`remove_inner`**
($\eta_{\text{cl}} \ge 1.68$) — combining all six EICrecon `#3011`
ECAL-rematched signal samples (`6,780,600` generated events) with the full
4,000-file (`4,000,000`-event) weighted Bethe–Heitler (BH) dielectron continuum
([Full Yee reanalysis with BH](yee-with-bh.md)).

Deterministic numerical outputs are stored in
[`analysis/data/femc_descoping/femc_xq2_loss_summary.json`](../analysis/data/femc_descoping/femc_xq2_loss_summary.json),
[`analysis/data/femc_descoping/femc_descoping_with_bh.json`](../analysis/data/femc_descoping/femc_descoping_with_bh.json),
and
[`analysis/data/femc_descoping/femc_descoping_summary.csv`](../analysis/data/femc_descoping/femc_descoping_summary.csv),
with the 6-panel publication summary figure in
[`docs/plots/femc-descoping-signal-plus-bh.png`](plots/femc-descoping-signal-plus-bh.png).

![ePIC fEMC descoping impact on Upsilon(1S,2S,3S) -> e+e- with Bethe-Heitler continuum](plots/femc-descoping-signal-plus-bh.png)

---

## 1. Motivation and track-to-cluster geometry validation

The earlier October 2026 fEMC descoping study predated both the EICrecon
`#3011` track-to-ECAL rematching fix ([Rematching guide](rematch-3011.md)) and
the weighted Bethe–Heitler continuum background. To evaluate all four fEMC
options offline on the rematched `26.07.1` signal tuples and `26.12.0` BH
candidate caches without regenerating Monte Carlo, we validated the mapping
between calorimeter cluster pseudorapidity $\eta_{\text{cl}}$ (used by
`AcceptFEMCElectronCluster` in `DVMP_Upsilon_Analysis.C` at the official
inner/outer boundary $\eta_{\text{cl}} = 1.68$) and vertex track pseudorapidity
$\eta_{\text{trk}}$ directly on the public `26.07.1` EDM4eic pilot files and a
1,000-event BH RECO RNTuple chunk:

- **Calorimeter boundary & solenoid bend:** `EcalBarrel` clusters terminate at
  $\eta_{\text{cl}} = 1.3789$ ($\eta_{\text{trk}} = 1.375$), while `EcalEndcapP`
  (`fEMC`) clusters begin at $\eta_{\text{cl}} = 1.364$–$1.372$. Bending of
  $p_T > 1.8\text{ GeV}$ decay electrons in the $1.7\text{ T}$ solenoid out to
  the fEMC face ($z \approx 3.2\text{ m}$) produces a narrow shift
  $\eta_{\text{cl}} - \eta_{\text{trk}}$ with median $+0.009$ (`+0.0092` in
  `9×275` $\Upsilon(1\text{S})$, `+0.0099` in `9×130` $\Upsilon(2\text{S})$, and
  `+0.0076` in `9×275` BH), mapping the cluster split $\eta_{\text{cl}} = 1.680$
  to $\eta_{\text{trk}} = 1.671$:
  - **`nominal`**: full barrel + fEMC acceptance.
  - **`remove_outer`**: reject decay candidates with either electron in outer
    fEMC ($1.375 \le \eta_{\text{trk}} < 1.671$, corresponding to
    $1.38 \le \eta_{\text{cl}} < 1.68$).
  - **`half_plane`** (`keep_xpos` $x > 0$ or `keep_yneg` $y < 0$): contiguous
    $180^\circ$ azimuthal fEMC sector for $\eta_{\text{trk}} \ge 1.375$.
  - **`remove_inner`**: reject decay candidates with either electron in inner
    high-$\eta$ fEMC ($\eta_{\text{trk}} \ge 1.671$, corresponding to
    $\eta_{\text{cl}} \ge 1.68$).
- **Event-by-event closure against cluster-level `reco-rematch3011`:** On the
  200 `26.07.1` signal pilot events, the offline $\eta_{\text{trk}}$ mask
  reproduces full cluster-level `AcceptFEMCElectronCluster` selection with
  **`200/200 = 100.0%` exact event identity for `remove_inner`** and
  **`199/200 = 99.5%` identity for `remove_outer`**, and **`181/182 = 99.45%`**
  track classification agreement on $p_T > 1.8\text{ GeV}$ fEMC tracks in the
  1,000-event BH RNTuple chunk (`< 0.62%` yield sensitivity between
  $\eta_{\text{trk}} = 1.671$ and $1.680$).
- **Full end-to-end `half_plane` realization and exact $SO(2)$ closure:**
  `DVMP_Upsilon_Analysis.C` restricted half-plane cluster cuts ($x > 0$ or
  $y < 0$) to legacy MC-assisted electron ID, and `UpsilonTree` does not store
  electron $\phi$. From the stored transverse momenta, the relative azimuthal
  opening angle $\Delta\phi_{ee} \in [0, \pi]$ is exact event-by-event:
  $\cos\Delta\phi_{ee} = (p_{T,ee}^2 - p_{T,e^+}^2 - p_{T,e^-}^2) / (2 p_{T,e^+} p_{T,e^-})$.
  Under azimuthal isotropy, the exact $SO(2)$-averaged survival probability is
  $P = 1$ (`0` daughters in fEMC), $P = 1/2$ (`1` daughter in fEMC), and
  $P = (\pi - \Delta\phi_{ee})/(2\pi)$ (`2` daughters in fEMC, where
  $\langle\Delta\phi_{ee}\rangle \approx 3.00\text{–}3.05\text{ rad}$ gives
  $P \approx 1.4\%$–$2.2\%$). In [`prepare_offline_fiducial_and_femc.py`](../analysis/scripts/background/prepare_offline_fiducial_and_femc.py),
  weighted BH templates and differential caches apply the exact $SO(2)$ weight
  $p_{\text{half}}$ per event (with exact deterministic fractional-survival ratio
  variance $(\sum w^2 p_{\text{half}}^2 - 2 r \sum w^2 p_{\text{half}} + r^2 \sum_{\text{gen}} w^2)/(\sum_{\text{gen}} w)^2$
  unified across [`project_bh.py`](../analysis/scripts/background/project_bh.py),
  [`two_energy_bh.py`](../analysis/scripts/background/two_energy_bh.py), and
  [`differential_bh.py`](../analysis/scripts/background/differential_bh.py)), while unweighted signal
  `UpsilonTree` tuples draw a deterministic seeded reaction-plane azimuth
  $\phi_{e^+} \sim \text{Uniform}(-\pi, \pi)$ (`keep_xpos`, $\cos\phi > 0$) so
  `half_plane` runs natively through `plot_femc_xq2.py`, DSCB calibration,
  3-state mass fitting, and 400-toy differential unfolding — matching the exact
  analytical integral to `0.01–0.16` percentage points across all 12 samples.

---

## 2. Official 2D `(x_B, Q²)` and `(x_V, Q²)` signal & BH yield-loss audits (`10 fb⁻¹` proton-tagged)

Running the preserved [`analysis/scripts/validation/plot_femc_xq2.py`](../analysis/scripts/validation/plot_femc_xq2.py)
engine across all four scenarios (with denominator invariance verified to
$10^{-12}$: truth-fraction ratio $= 1.0000$ and truth-shape total variation
$= 0.0000$ for every state, beam energy, and fEMC geometry) gives the following
proton-tagged signal and BH `8–12 GeV` losses relative to `nominal`
([`femc_xq2_loss_summary.json`](../analysis/data/femc_descoping/femc_xq2_loss_summary.json)):

| Selection mode | State | Beam | Nominal MC | Yield ($10\text{ fb}^{-1}$) | Cond. eff. | `remove_outer` sig / BH loss | `half_plane` sig (exact) / BH loss | `remove_inner` sig / BH loss |
|---|---|---|---:|---:|---:|---:|---:|---:|
| Offline fiducial ($\min p_{T,e} > 1.8\text{ GeV}$, $\|\Delta\eta_{ee}\| < 2.8$) | $\Upsilon(1\text{S})$ | `9×130` | 111,256 | 132.17 | 11.24% | **9.55%** / 11.51% | 21.21% (21.12%) / 30.71% | 32.25% / 49.41% |
| Offline fiducial | $\Upsilon(1\text{S})$ | `9×275` | 176,801 | 326.58 | 15.69% | **10.02%** / 12.26% | 23.20% (23.21%) / 37.05% | 34.72% / 58.49% |
| Offline fiducial | $\Upsilon(2\text{S})$ | `9×130` | 141,049 | 39.05 | 13.33% | **11.21%** / 11.51% | 25.70% (25.54%) / 30.71% | 39.31% / 49.41% |
| Offline fiducial | $\Upsilon(2\text{S})$ | `9×275` | 235,155 | 97.58 | 18.37% | **11.40%** / 12.26% | 26.82% (26.96%) / 37.05% | 41.02% / 58.49% |
| Offline fiducial | $\Upsilon(3\text{S})$ | `9×130` | 141,464 | 31.84 | 13.58% | **11.40%** / 11.51% | 26.15% (26.25%) / 30.71% | 40.51% / 49.41% |
| Offline fiducial | $\Upsilon(3\text{S})$ | `9×275` | 236,745 | 81.06 | 18.87% | **11.73%** / 12.26% | 28.16% (28.25%) / 37.05% | 43.11% / 58.49% |
| Unfiltered rematched acceptance | $\Upsilon(1\text{S})$ | `9×130` | 125,053 | 148.56 | 12.64% | **9.15% / 4.07%**$^\dagger$ | 24.05% (24.01%) / 44.44% | 38.47% / 84.69% |
| Unfiltered rematched acceptance | $\Upsilon(1\text{S})$ | `9×275` | 198,265 | 366.23 | 17.59% | **9.53% / 4.67%**$^\dagger$ | 25.83% (25.86%) / 45.65% | 40.70% / 85.57% |
| Unfiltered rematched acceptance | $\Upsilon(2\text{S})$ | `9×130` | 158,173 | 43.79 | 14.95% | **10.45% / 4.07%**$^\dagger$ | 28.33% (28.16%) / 44.44% | 45.38% / 84.69% |
| Unfiltered rematched acceptance | $\Upsilon(2\text{S})$ | `9×275` | 263,532 | 109.36 | 20.59% | **10.60% / 4.67%**$^\dagger$ | 29.26% (29.41%) / 45.65% | 46.88% / 85.57% |
| Unfiltered rematched acceptance | $\Upsilon(3\text{S})$ | `9×130` | 158,815 | 35.74 | 15.25% | **10.58% / 4.07%**$^\dagger$ | 28.76% (28.83%) / 44.44% | 46.56% / 84.69% |
| Unfiltered rematched acceptance | $\Upsilon(3\text{S})$ | `9×275` | 265,009 | 90.74 | 21.12% | **10.89% / 4.67%**$^\dagger$ | 30.45% (30.55%) / 45.65% | 48.72% / 85.57% |

$^\dagger$Denotes integrated regimes where **BH loss is smaller than signal loss** ($\mathcal{R}_{B/S} = r_{\text{BH}} / r_S > 1$, i.e. descoping favors background over signal; analyzed in detail in Section 4).

### Kinematic mechanism in `(x_V, Q²)` and laboratory rapidity

In ePIC collisions ($9\text{ GeV}$ electron along $-\hat{z}$, $130$ or
$275\text{ GeV}$ proton along $+\hat{z}$ toward `fEMC`), quarkonium laboratory
rapidity is tied directly to $x_V = (Q^2 + M_\Upsilon^2)/(W_{\gamma p}^2 + Q^2 - m_p^2)$:

$$
y_\Upsilon \simeq \ln\!\left(\frac{2 E_p \, x_V}{M_\Upsilon}\right).
$$

- **Inner-ring removal (`remove_inner`, $\eta_{\text{cl}} \ge 1.68$):**
  Wipes out **$79\%$–$100\%$ of selected $\Upsilon(1\text{S})$ events for
  $x_V \ge 0.05$ at `9×275`** ($76\%$–$100\%$ for $x_V \ge 0.10$ at `9×130`),
  eliminating forward $y_\Upsilon > 1.2$ near-threshold ($W_{\gamma p} \le 45\text{ GeV}$)
  sensitivity.
- **Half-plane fEMC (`keep_xpos` / `keep_yneg`):** Loses **$21.1\%$–$28.3\%$** of
  integrated fiducial signal ($24.0\%$–$30.6\%$ unfiltered) and **$48\%$–$95\%$**
  across high-$x_V$ bins ($x_V \ge 0.05$ at `9×275`), because forward
  $\Upsilon$ pairs sending both back-to-back leptons into fEMC survive a
  $180^\circ$ sector only $\sim 1.4\%$–$2.2\%$ of the time.
- **Outer-ring removal (`remove_outer`, $1.38 \le \eta_{\text{cl}} < 1.68$):**
  Limits integrated fiducial signal loss to **$9.6\%$–$11.7\%$** and keeps
  bin-by-bin $x_V$ loss $\le 23\%$ across the entire kinematic range.

---

## 3. Full 4-scenario Signal + Bethe–Heitler mass fits and differential unfolding

Combining the rematched $\Upsilon(1\text{S}, 2\text{S}, 3\text{S})$ signal with
the 4M-event weighted BH continuum under the spike-free offline daughter-fiducial
selection (`exp_quadratic`, $1.0\times\sigma_{\text{BH}}$,
[`femc_descoping_with_bh.json`](../analysis/data/femc_descoping/femc_descoping_with_bh.json))
across **all four scenarios** (`nominal`, `remove_outer`, `half_plane`, and
`remove_inner`) yields:

| Working point (offline fiducial) | fEMC scenario | True $(1\text{S}, 2\text{S}, 3\text{S})$ | BH ($8$–$12\text{ GeV}$) | Fitted $N_{1\text{S}}$ (`68%` PL) | Fitted $N_{2\text{S}}$ (`68%` PL) | Fitted $N_{3\text{S}}$ (`68%` PL) | $1\text{S}$ `±2σ` $\mathcal{R}_{B/S}$ | $1\text{S}$ `±2σ` $S/\sqrt{S+B}$ ($\Delta\mathcal{L}_{\text{eff}}/\mathcal{L}$) | Unfolded $1\text{S}$ $b_{p_T^2}$ ($\text{GeV}^{-2}$) |
|---|---|---|---|---|---|---|---:|---|---|
| `9×275` tagged, $2.5\text{ fb}^{-1}$ | `nominal` | $(81.6,\,24.4,\,20.3)$ | $844.4 \pm 18.2$ | $78.2\ [60.8,\,97.6]$ | $24.3\ [12.5,\,37.9]$ | $20.5\ [9.0,\,34.0]$ | 1.000 | **5.74** (0.0%) | $2.45^{+0.82}_{-0.76}$ (`±2σ`/`±3σ`: `PASS`) |
| `9×275` tagged, $2.5\text{ fb}^{-1}$ | `remove_outer` | $(73.5,\,21.6,\,17.9)$ | $740.8 \pm 16.0$ | $70.1\ [53.9,\,88.4]$ | $19.9\ [9.1,\,32.4]$ | $17.2\ [6.8,\,29.6]$ | 0.979 | **5.48** (9.0%) | $2.44^{+0.86}_{-0.80}$ (`±2σ`/`±3σ`: `PASS`) |
| `9×275` tagged, $2.5\text{ fb}^{-1}$ | `half_plane` | $(62.7,\,17.9,\,14.6)$ | $531.5 \pm 11.5$ | $60.5\ [47.2,\,75.4]$ | $17.9\ [9.0,\,28.2]$ | $14.4\ [6.0,\,24.3]$ | 0.783 | 5.43 (10.6%) | $2.46^{+0.87}_{-0.81}$ (`±3σ`: `NOT_VALIDATED`) |
| `9×275` tagged, $2.5\text{ fb}^{-1}$ | `remove_inner` | $(53.3,\,14.4,\,11.5)$ | $350.5 \pm 7.8$ | $51.9\ [41.1,\,63.8]$ | $15.3\ [8.3,\,23.4]$ | $11.4\ [5.0,\,18.9]$ | 0.571 | 5.44 (10.4%) | $2.46^{+0.88}_{-0.82}$ (`±3σ`: `NOT_VALIDATED`) |
| `9×130` tagged, $1.0\text{ fb}^{-1}$ | `nominal` | $(13.2,\,3.9,\,3.2)$ | $152.7 \pm 7.2$ | $13.2\ [6.5,\,22.0]$ | $4.1\ [0.0,\,10.4]^*$ | $2.8\ [0.0,\,8.7]^*$ | 1.000 | **2.27** (0.0%) | — (`NO_FEASIBLE_SLOPE_BINNING`) |
| `9×130` tagged, $1.0\text{ fb}^{-1}$ | `remove_outer` | $(12.0,\,3.5,\,2.8)$ | $135.2 \pm 6.4$ | $11.8\ [5.7,\,20.1]$ | $3.6\ [0.0,\,9.5]^*$ | $2.4\ [0.0,\,8.0]^*$ | 0.978 | **2.17** (8.3%) | — (`NO_FEASIBLE_SLOPE_BINNING`) |
| `9×130` tagged, $1.0\text{ fb}^{-1}$ | `half_plane` | $(10.4,\,2.9,\,2.4)$ | $105.8 \pm 5.0$ | $10.5\ [5.1,\,17.6]$ | $3.1\ [0.0,\,8.2]^*$ | $2.3\ [0.0,\,7.1]^*$ | 0.837 | 2.14 (11.1%) | — (`NO_FEASIBLE_SLOPE_BINNING`) |
| `9×130` tagged, $1.0\text{ fb}^{-1}$ | `remove_inner` | $(9.0,\,2.4,\,1.9)$ | $77.3 \pm 3.6$ | $9.2\ [4.5,\,15.1]$ | $2.6\ [0.0,\,6.8]^*$ | $2.1\ [0.0,\,6.1]^*$ | 0.664 | 2.12 (12.2%) | — (`NO_FEASIBLE_SLOPE_BINNING`) |
| `9×130` tagged, $10.0\text{ fb}^{-1}$ | `nominal` | $(132.2,\,39.0,\,31.8)$ | $1,527.5 \pm 72.0$ | $132.0\ [107.8,\,158.6]$ | $40.7\ [24.3,\,59.0]$ | $28.0\ [13.1,\,44.8]$ | 1.000 | **7.17** (0.0%) | $2.81^{+0.77}_{-0.71}$ (`PASS_CONDITIONAL`) |
| `9×130` tagged, $10.0\text{ fb}^{-1}$ | `remove_outer` | $(119.5,\,34.7,\,28.2)$ | $1,351.6 \pm 63.8$ | $117.8\ [95.4,\,142.6]$ | $35.9\ [20.8,\,52.9]$ | $24.5\ [10.8,\,40.1]$ | 0.978 | **6.86** (8.3%) | $2.83^{+0.82}_{-0.75}$ (`PASS_CONDITIONAL`) |
| `9×130` tagged, $10.0\text{ fb}^{-1}$ | `half_plane` | $(104.1,\,29.0,\,23.5)$ | $1,058.4 \pm 49.8$ | $104.6\ [85.2,\,126.0]$ | $31.0\ [18.1,\,45.7]$ | $23.2\ [11.4,\,36.7]$ | 0.837 | 6.76 (11.1%) | $2.83^{+0.84}_{-0.77}$ (`PASS_CONDITIONAL`) |
| `9×130` tagged, $10.0\text{ fb}^{-1}$ | `remove_inner` | $(89.5,\,23.7,\,18.9)$ | $772.7 \pm 36.4$ | $91.7\ [75.4,\,109.5]$ | $26.0\ [15.4,\,38.1]$ | $21.4\ [11.7,\,32.5]$ | 0.664 | 6.71 (12.2%) | $2.80^{+0.87}_{-0.81}$ (`PASS_CONDITIONAL`) |
| `9×275` inclusive, $10.0\text{ fb}^{-1}$ | `nominal` | $(496.1,\,148.8,\,123.1)$ | $7,848.5 \pm 165.8$ | $473.8\ [419.4,\,531.6]$ | $139.6\ [103.6,\,178.2]$ | $127.9\ [92.8,\,165.8]$ | 1.000 | **12.72** (0.0%) | — |
| `9×275` inclusive, $10.0\text{ fb}^{-1}$ | `remove_outer` | $(445.7,\,131.6,\,108.6)$ | $6,927.0 \pm 146.7$ | $420.0\ [368.9,\,474.5]$ | $113.3\ [80.2,\,148.9]$ | $109.2\ [76.9,\,144.3]$ | 0.976 | **12.15** (8.8%) | — |
| `9×275` inclusive, $10.0\text{ fb}^{-1}$ | `half_plane` | $(381.0,\,109.4,\,89.2)$ | $5,552.2 \pm 117.4$ | $367.0\ [324.7,\,411.8]$ | $104.9\ [76.9,\,135.1]$ | $95.5\ [68.7,\,124.4]$ | 0.881 | 11.81 (13.8%) | — |
| `9×275` inclusive, $10.0\text{ fb}^{-1}$ | `remove_inner` | $(323.4,\,88.8,\,71.4)$ | $4,325.6 \pm 92.2$ | $319.4\ [284.5,\,356.1]$ | $93.2\ [69.9,\,118.3]$ | $81.4\ [59.5,\,104.8]$ | 0.774 | 11.55 (17.6%) | — |
| `9×130` inclusive, $10.0\text{ fb}^{-1}$ | `nominal` | $(320.5,\,95.7,\,77.8)$ | $4,196.9 \pm 197.6$ | $320.6\ [279.8,\,364.2]$ | $90.5\ [63.7,\,119.5]$ | $72.7\ [47.7,\,100.0]$ | 1.000 | **10.90** (0.0%) | — |
| `9×130` inclusive, $10.0\text{ fb}^{-1}$ | `remove_outer` | $(289.3,\,85.0,\,69.0)$ | $3,739.3 \pm 176.2$ | $288.8\ [250.7,\,329.7]$ | $81.0\ [56.1,\,108.1]$ | $65.5\ [42.2,\,91.1]$ | 0.989 | **10.40** (9.0%) | — |
| `9×130` inclusive, $10.0\text{ fb}^{-1}$ | `half_plane` | $(255.4,\,72.6,\,58.6)$ | $3,161.1 \pm 148.8$ | $257.9\ [224.2,\,293.9]$ | $71.1\ [49.3,\,94.9]$ | $58.4\ [37.9,\,80.8]$ | 0.913 | 10.13 (13.6%) | — |
| `9×130` inclusive, $10.0\text{ fb}^{-1}$ | `remove_inner` | $(222.5,\,60.9,\,48.5)$ | $2,601.2 \pm 122.4$ | $227.9\ [198.7,\,259.1]$ | $61.0\ [42.2,\,81.4]$ | $50.9\ [33.5,\,70.1]$ | 0.827 | 9.88 (17.9%) | — |

$^*$Zero-bounded (`LOWER_AT_ZERO`) profile-likelihood interval; all unstarred entries are `TWO_SIDED`, and all `±2σ` peak-window comparisons hold the mass window fixed to the common `nominal` `±2σ` boundary across all four geometries (`window_pm2sigma_common_GeV` in [`femc_descoping_with_bh.json`](../analysis/data/femc_descoping/femc_descoping_with_bh.json)). Note that in `9×275` $2.5\text{ fb}^{-1}$ differential unfolding, **both `half_plane` and `remove_inner` fail `±3σ` $\Upsilon(1\text{S})$ $p_T^2$ slope validation (`NOT_VALIDATED`)**, leaving `remove_outer` as the **only** descoped geometry that passes both `±2σ` and `±3σ` validation gates.

---

## 4. BH-vs-signal selectivity ($\mathcal{R}_{B/S}$) and regimes where descoping favors background over signal

To quantify how background retention compounds signal acceptance loss, define the
**BH-to-signal retention selectivity ratio** $\mathcal{R}_{B/S}$ and the
resulting **effective luminosity loss** $\Delta\mathcal{L}_{\text{eff}}/\mathcal{L}$
from peak counting significance $Z = S / \sqrt{S + B}$:

$$
\mathcal{R}_{B/S} \equiv \frac{r_{\text{BH}}}{r_S}
  = \frac{\epsilon_{\text{BH}}/\epsilon_{\text{BH,nom}}}{\epsilon_S/\epsilon_{S,\text{nom}}}
  = \frac{(S/B)_{\text{nom}}}{(S/B)_{\text{desc}}},
\qquad
\frac{\Delta\mathcal{L}_{\text{eff}}}{\mathcal{L}} \equiv 1 - \left(\frac{Z_{\text{desc}}}{Z_{\text{nom}}}\right)^{\!2}
  = 1 - r_S \cdot \frac{1 + (B/S)_{\text{nom}}}{1 + \mathcal{R}_{B/S}\,(B/S)_{\text{nom}}}.
$$

Whenever **$\mathcal{R}_{B/S} > 1$**, the descoped detector retains a **higher
fraction of BH background than $\Upsilon$ signal**, simultaneously reducing
$S/B$ purity and pushing the effective luminosity penalty
$\Delta\mathcal{L}_{\text{eff}}/\mathcal{L}$ **strictly above** the raw signal
loss $1 - r_S$ (evaluated in the common fixed `nominal` `±2σ` window for working points and in the exact `h_EventCount`-normalized `±105 MeV` event-level phase-space profiles across `W`, `y`, and `pT²`, where inclusive selections retain all topologies `1–4`, giving summed nominal `W`-profile $\Upsilon(1\text{S})$ yields and purities of **$241.50$ / $49.15\%$** at `9×130` $10\text{ fb}^{-1}$ and **$364.81$ / $44.33\%$** at `9×275` $10\text{ fb}^{-1}$, alongside **$98.69$ / $52.00\%$** and **$59.96$ / $55.46\%$** proton-tagged):

| Selection & Kinematic Regime ($\Upsilon(1\text{S})$ `±2σ` unless noted) | Nominal $S_0$ / $B_0$ ($Z_0$) | `remove_outer`: $r_S$, $r_{\text{BH}}$, $\mathcal{R}_{B/S}$ ($\Delta\mathcal{L}_{\text{eff}}/\mathcal{L}$) | `half_plane`: $r_S$, $r_{\text{BH}}$, $\mathcal{R}_{B/S}$ ($\Delta\mathcal{L}_{\text{eff}}/\mathcal{L}$) | `remove_inner`: $r_S$, $r_{\text{BH}}$, $\mathcal{R}_{B/S}$ ($\Delta\mathcal{L}_{\text{eff}}/\mathcal{L}$) |
|---|---|---|---|---|
| **Unfiltered** `9×275` tagged $2.5\text{ fb}^{-1}$ (`1S ±2σ`) | 67.8 / 210.3 (4.06) | $0.903, 0.961$, **$\mathbf{1.064}$** (**13.9%** vs 9.7% $\Delta S$) | $0.781, 0.538$, $0.688$ ($-2.2\%$ artificial$^\ddagger$) | $0.670, 0.124$, $0.185$ ($-74.6\%$ artificial$^\ddagger$) |
| **Unfiltered** `9×130` tagged $10\text{ fb}^{-1}$ (`1S ±2σ`) | 111.6 / 378.5 (5.04) | $0.907, 0.959$, **$\mathbf{1.058}$** (**13.2%** vs 9.3% $\Delta S$) | $0.792, 0.557$, $0.703$ ($-2.8\%$ artificial$^\ddagger$) | $0.683, 0.157$, $0.230$ ($-68.6\%$ artificial$^\ddagger$) |
| **Unfiltered** `9×275` inclusive $10\text{ fb}^{-1}$ (`1S ±2σ`) | 412.6 / 1,755.2 (8.86) | $0.901, 0.948$, **$\mathbf{1.051}$** (**13.5%** vs 9.9% $\Delta S$) | $0.780, 0.570$, $0.731$ ($0.3\%$ artificial$^\ddagger$) | $0.666, 0.198$, $0.297$ ($-54.7\%$ artificial$^\ddagger$) |
| **Unfiltered** `9×275` tagged forward $y_\Upsilon \in [0.8, 1.4)$ | 17.6 / 31.7 (2.51) | $0.827, 0.930$, **$\mathbf{1.125}$** (**23.4%** vs 17.3% $\Delta S$) | $0.634, 0.549$, $0.866$ (30.6% vs 36.6% $\Delta S$) | $0.441, 0.168$, $0.381$ (26.8% vs 55.9% $\Delta S$) |
| **Unfiltered** `9×275` tagged very forward $y_\Upsilon \in [1.4, 2.4)$ | 6.7 / 15.5 (1.42) | $0.848, 0.923$, **$\mathbf{1.089}$** (**20.2%** vs 15.2% $\Delta S$) | $0.415, 0.432$, **$\mathbf{1.041}$** (**59.6%** vs 58.5% $\Delta S$) | $0.076, 0.029$, $0.376$ (86.5% vs 92.4% $\Delta S$) |
| **Fiducial** `9×275` tagged $2.5\text{ fb}^{-1}$ (integrated `1S ±2σ`) | 59.2 / 47.0 (5.74) | $0.902, 0.883$, $0.979$ (9.0% vs 9.8% $\Delta S$) | $0.808, 0.632$, $0.783$ (10.6% vs 19.2% $\Delta S$) | $0.726, 0.414$, $0.571$ (10.4% vs 27.4% $\Delta S$) |
| **Fiducial** `9×275` tagged central $y_\Upsilon \in [0.0, 0.8)$ | 26.8 / 14.1 (4.19) | $0.931, 0.849$, $0.912$ (4.0% vs 6.9% $\Delta S$) | $0.932, 0.803$, $0.862$ (2.2% vs 6.8% $\Delta S$) | $0.932, 0.758$, $0.813$ (0.3% vs 6.8% $\Delta S$) |
| **Fiducial** `9×275` tagged forward $y_\Upsilon \in [0.8, 1.4)$ | 16.5 / 17.6 (2.82) | $0.816, 0.875$, **$\mathbf{1.072}$** (**21.4%** vs 18.4% $\Delta S$) | $0.643, 0.588$, $0.915$ (32.8% vs 35.7% $\Delta S$) | $0.470, 0.302$, $0.642$ (42.3% vs 53.0% $\Delta S$) |
| **Fiducial** `9×275` tagged very forward $y_\Upsilon \in [1.4, 2.4)$ | 6.5 / 12.8 (1.48) | $0.844, 0.907$, **$\mathbf{1.075}$** (**19.6%** vs 15.6% $\Delta S$) | $0.413, 0.418$, **$\mathbf{1.012}$** (**59.0%** vs 58.7% $\Delta S$) | $0.078, 0.035$, $0.444$ (87.6% vs 92.2% $\Delta S$) |
| **Fiducial** `9×130` tagged $10\text{ fb}^{-1}$ forward $y_\Upsilon \in [0.8, 1.4)$ | 27.2 / 31.0 (3.56) | $0.815, 0.881$, **$\mathbf{1.081}$** (**21.9%** vs 18.5% $\Delta S$) | $0.633, 0.587$, $0.927$ (34.1% vs 36.7% $\Delta S$) | $0.452, 0.293$, $0.649$ (44.5% vs 54.8% $\Delta S$) |
| **Fiducial** `9×130` tagged $10\text{ fb}^{-1}$ very forward $y_\Upsilon \in [1.4, 2.4)$ | 9.1 / 17.7 (1.76) | $0.860, 0.939$, **$\mathbf{1.092}$** (**18.9%** vs 14.0% $\Delta S$) | $0.457, 0.473$, **$\mathbf{1.035}$** (**55.3%** vs 54.3% $\Delta S$) | $0.093, 0.030$, $0.326$ (83.2% vs 90.7% $\Delta S$) |
| **Fiducial** `9×275` tagged near-threshold $W_{\gamma p} \in [20, 45)\text{ GeV}$ | 18.6 / 26.5 (2.77) | $0.821, 0.890$, **$\mathbf{1.085}$** (**21.8%** vs 17.9% $\Delta S$) | $0.537, 0.488$, $0.909$ (43.3% vs 46.3% $\Delta S$) | $0.289, 0.147$, $0.510$ (59.5% vs 71.1% $\Delta S$) |
| **Fiducial** `9×130` tagged near-threshold $W_{\gamma p} \in [20, 45)\text{ GeV}$ | 66.9 / 74.3 (5.63) | $0.865, 0.873$, **$\mathbf{1.009}$** (**13.9%** vs 13.5% $\Delta S$; `13.2%` incl.) | $0.684, 0.635$, $0.928$ (28.9% vs 31.6% $\Delta S$) | $0.487, 0.371$, $0.761$ (44.0% vs 51.3% $\Delta S$) |
| **Fiducial** `9×130` inclusive $10\text{ fb}^{-1}$ excited $\Upsilon(2\text{S} / 3\text{S})$ | 72.7 / 244.1 (`2S`), 56.6 / 214.3 (`3S`) | $0.889, 0.891$, **$\mathbf{1.003\text{–}1.006}$** (**11.4%–11.8%**) | $0.787, 0.744$, $0.946\text{–}0.950$ (17.9%–18.5%) | $0.691, 0.601$, $0.871\text{–}0.883$ (23.3%–24.8%) |

$^\ddagger$Negative or near-zero $\Delta\mathcal{L}_{\text{eff}}/\mathcal{L}$ in the *unfiltered* `half_plane` and `remove_inner` rows reflects cutting out the unphysical soft/collinear BH flood ($p_{T,e} \le 1.8\text{ GeV}$, $|\Delta\eta_{ee}| \ge 2.8$) in inner fEMC by removing detector acceptance rather than applying the free software fiducial cut (`nominal` fiducial achieves $Z = 5.74$, outperforming unfiltered `remove_inner` and `half_plane` while keeping $1.53\times$ and $1.30\times$ more signal).

### Four physical takeaways from the selectivity & performance-loss evaluation

1. **Why unfiltered `remove_outer` favors background globally ($\mathcal{R}_{B/S} = 1.05\text{–}1.13 > 1$):**
   Before daughter kinematic cuts, collinear BH pairs straddle the outer fEMC
   ring ($1.38 \le \eta_{\text{cl}} < 1.68$) — sending one forward electron into
   inner fEMC ($\eta_{\text{cl}} \ge 1.68$) and the recoil partner into the
   central barrel ($|\eta_{\text{cl}}| < 1.38$) — so `remove_outer` rejects only
   $4.1\%$–$5.3\%$ of BH while rejecting $9.2\%$–$10.9\%$ of central-forward
   $\Upsilon$ signal. That $\mathcal{R}_{B/S} > 1$ penalty inflates effective
   luminosity loss by $+35\%$ to $+48\%$ beyond raw signal loss (`13.0%–13.9%` vs
   `9.2%–9.8%`, and up to `17.7%` in mass-fit variance). Applying the offline
   daughter-fiducial cut ($\min p_{T,e} > 1.8\text{ GeV}$, $|\Delta\eta_{ee}| < 2.8$)
   eliminates this global penalty (`integrated` $\mathcal{R}_{B/S} = 0.975\text{–}0.989 < 1$,
   $\Delta\mathcal{L}_{\text{eff}}/\mathcal{L} = 8.3\%$–$9.0\%$).
2. **Forward rapidity ($y_\Upsilon \ge 0.8$) at both energies and `9×275`
   near-threshold photoproduction ($W_{\gamma p} < 45\text{ GeV}$) remain
   background-favoring ($\mathcal{R}_{B/S} > 1$) after the fiducial cut, while
   `9×130` low-$W$ stays milder (`13.2%–13.9%`):** For $y_\Upsilon \in [0.8, 2.4)$
   at both `9×130` and `9×275` — and for $20 \le W_{\gamma p} < 45\text{ GeV}$ at
   `9×275` ($y_\Upsilon \simeq 1.1\text{–}2.0$) — massive $\Upsilon \to e^+e^-$
   decays place one or both high-$p_T$ daughters directly into `[1.38, 1.68)`
   more frequently than wider-$|\Delta\eta_{ee}|$ BH pairs, giving
   **$\mathcal{R}_{B/S} = 1.072\text{–}1.092$** (`1.066` inclusive) for
   `remove_outer` and inflating its effective luminosity loss to **`18.9%–21.9%`**
   (vs `14.0%–18.5%` signal loss). By contrast, at the lower `9×130` proton beam
   energy the same $20 \le W_{\gamma p} < 45\text{ GeV}$ interval maps to more
   central laboratory rapidities ($y_\Upsilon \simeq 0.4\text{–}1.3$), keeping
   `remove_outer` near neutral selectivity ($\mathcal{R}_{B/S} = 1.009$ tagged,
   $0.997$ inclusive) and **`13.9%` tagged / `13.2%` inclusive** effective
   luminosity loss (`13.4%–13.5%` signal loss). At $y_\Upsilon \ge 1.4$,
   **`half_plane` also reaches $\mathcal{R}_{B/S} = 0.999\text{–}1.035$** (`1.041`
   unfiltered) because back-to-back $\Upsilon$ pairs with two fEMC daughters are
   rejected $\sim 98\%$ of the time, driving `half_plane` effective luminosity
   loss to **`55.3%–59.0%`** (and `remove_inner` to **`83.2%–87.6%`**).
3. **Why integrated $\mathcal{L}_{\text{eff}}/\mathcal{L}$ alone must be paired
   with kinematic reach and unfolding stability:** In integrated counts at
   `9×275` ($2.5\text{ fb}^{-1}$ fiducial), `remove_outer` ($Z = 5.48$,
   $\Delta\mathcal{L}_{\text{eff}}/\mathcal{L} = 9.0\%$), `half_plane` ($Z = 5.43$,
   $10.6\%$), and `remove_inner` ($Z = 5.44$, $10.4\%$) appear within $\sim 1.6$
   percentage points in integrated peak significance only because `half_plane`
   and `remove_inner` discard the lower-purity forward region ($y_\Upsilon > 1.2$).
   In inclusive $10\text{ fb}^{-1}$ operation (higher $B/S$), the integrated
   effective luminosity gap widens to **`8.8%–9.0%` (`remove_outer`) vs
   `13.6%–13.8%` (`half_plane`) vs `17.6%–17.9%` (`remove_inner`)**.
4. **Overall ranking across all four options:** **`remove_outer` is decisively
   preferred** among all descoped geometries: it loses `< 10%` of integrated
   effective luminosity (`8.3%–9.0%`), costs `13.2%–13.9%` in `9×130` low-$W$
   ($20\text{–}45\text{ GeV}$) and bounds forward $y_\Upsilon \ge 0.8$ (and
   `9×275` low-$W$) effective luminosity loss at `18.9%–21.9%` (vs `28.9%–59.0%`
   for `half_plane` and `42.3%–87.6%` for `remove_inner`), preserves high-$x_V$
   near-threshold acceptance ($\le 23\%$ loss vs `48%–95%` for `half_plane` and
   `76%–100%` for `remove_inner`), and is the **only** descoped configuration
   that keeps both `±2σ` and `±3σ` unfolded $\Upsilon(1\text{S})$ $p_T^2$ slopes
   in `PASS_CONDITIONAL` validation.

---

## 5. Reproducing the 4-scenario offline fiducial & fEMC descoping studies

```bash
# 1. Build all seven denominator-preserving offline-fiducial & fEMC-masked signal and BH workspaces
#    (nominal, remove_outer, half_plane, remove_inner across fiducial and unfiltered modes)
python3 upsilon.py background prepare-offline --workers 2

# 2. Run the spike-free offline-fiducial Signal + BH Yee reanalysis & render figures
python3 upsilon.py background analysis \
  --tagged-workspace work/offline_studies/fiducial_nominal/workspaces/tagged \
  --inclusive-workspace work/offline_studies/fiducial_nominal/workspaces/inclusive \
  --bh-templates-dir work/offline_studies/fiducial_nominal/bh_templates \
  --bh-candidates-dir work/offline_studies/fiducial_nominal/bh_candidates \
  --results-dir analysis/data/bh_yee_fiducial \
  --work-out-dir work/offline_studies/fiducial_nominal/yee_run \
  --diff-workers 2 --allow-modified-signal
python3 upsilon.py background figures \
  --results-dir analysis/data/bh_yee_fiducial \
  --name-tag fiducial --subtitle-tag "offline daughter fiducial"

# 3. Run the 4-scenario ECAL-rematched fEMC descoping + BH study, selectivity audit & 6-panel figure
python3 upsilon.py background femc --mass-toys 200 --diff-toys 400 --workers 2
```
