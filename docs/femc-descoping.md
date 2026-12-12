# ECAL-rematched fEMC descoping study with the Bethe–Heitler continuum

This document records the complete reassessment of forward electromagnetic
calorimeter (`fEMC`, `EcalEndcapP`) descoping options for exclusive
$\Upsilon(1\text{S}, 2\text{S}, 3\text{S}) \to e^{+}e^{-}$ in ePIC, combining
all six EICrecon `#3011` ECAL-rematched signal samples (`6,780,600` generated
events) with the full 4,000-file (`4,000,000`-event) weighted Bethe–Heitler
(BH) dielectron continuum under the spike-free offline daughter-fiducial
selection ([Full Yee reanalysis with BH](yee-with-bh.md)).

Deterministic numerical outputs are stored in
[`analysis/data/femc_descoping/femc_xq2_loss_summary.json`](../analysis/data/femc_descoping/femc_xq2_loss_summary.json),
[`analysis/data/femc_descoping/femc_descoping_with_bh.json`](../analysis/data/femc_descoping/femc_descoping_with_bh.json),
and
[`analysis/data/femc_descoping/femc_descoping_summary.csv`](../analysis/data/femc_descoping/femc_descoping_summary.csv),
with the 4-panel publication summary figure in
[`docs/plots/femc-descoping-signal-plus-bh.png`](plots/femc-descoping-signal-plus-bh.png).

![ePIC fEMC descoping impact on Upsilon(1S,2S,3S) -> e+e- with Bethe-Heitler continuum](plots/femc-descoping-signal-plus-bh.png)

---

## 1. Motivation and track-to-cluster geometry validation

The earlier October 2026 fEMC descoping study predated both the EICrecon
`#3011` track-to-ECAL rematching fix ([Rematching guide](rematch-3011.md)) and
the weighted Bethe–Heitler continuum background. To evaluate all fEMC descoping
options offline on the rematched `26.07.1` signal tuples and `26.12.0` BH
candidate caches without regenerating Monte Carlo, we validated the mapping
between calorimeter cluster pseudorapidity $\eta_{\text{cl}}$ (used by
`AcceptFEMCElectronCluster` in `DVMP_Upsilon_Analysis.C` at the official inner/outer
boundary $\eta_{\text{cl}} = 1.68$) and vertex track pseudorapidity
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
  - **`remove_inner`**: reject decay candidates with either electron in inner
    high-$\eta$ fEMC ($\eta_{\text{trk}} \ge 1.671$, corresponding to
    $\eta_{\text{cl}} \ge 1.68$).
- **Event-by-event closure against cluster-level `reco-rematch3011`:** On the
  200 `26.07.1` signal pilot events, the offline $\eta_{\text{trk}}$ mask
  reproduces full cluster-level `AcceptFEMCElectronCluster` selection with
  **`200/200 = 100.0%` exact event identity for `remove_inner`** and
  **`199/200 = 99.5%` identity for `remove_outer`**, and **`181/182 = 99.45%`**
  track classification agreement on $p_T > 1.8\text{ GeV}$ fEMC tracks in the
  1,000-event BH RNTuple chunk. Varying the split between $\eta_{\text{trk}} = 1.671$
  and $1.680$ changes selected signal and BH yields by at most $0.53\%$–$0.62\%$.
- **Exact azimuthal-isotropy accounting for legacy half-plane options (`keep_xpos`, `keep_yneg`):**
  `DVMP_Upsilon_Analysis.C` restricts half-plane cluster cuts ($x > 0$ or
  $y < 0$) to legacy MC-assisted electron ID, and `UpsilonTree` does not store
  electron $\phi$. However, from the transverse two-body opening angle
  $\cos\Delta\phi_{ee} = (p_{T,ee}^2 - p_{T,e^+}^2 - p_{T,e^-}^2) / (2 p_{T,e^+} p_{T,e^-}) \in [-1, 1]$
  and exact azimuthal isotropy of $e+p$ collisions, the survival probability of
  each event under any contiguous $180^\circ$ fEMC half-plane is exact:
  $P = 1$ (`0` daughters in fEMC), $P = 1/2$ (`1` daughter in fEMC), and
  $P = (\pi - \Delta\phi_{ee}) / (2\pi)$ (`2` daughters in fEMC, which is
  $\approx 1.3\%$–$2.3\%$ because $M_\Upsilon \gg p_{T,\Upsilon}$ makes the
  pair nearly back-to-back with $\langle\Delta\phi_{ee}\rangle \approx 3.00\text{ rad}$).

---

## 2. Official 2D `(x_B, Q²)` and `(x_V, Q²)` signal yield-loss audits (`10 fb⁻¹` proton-tagged)

Running the preserved [`analysis/scripts/validation/plot_femc_xq2.py`](../analysis/scripts/validation/plot_femc_xq2.py)
engine across all three states and both beam energies (preserving every
generated row and `h_EventCount` denominator so truth-fraction ratios equal
`1.0000` and truth-shape total variation equals `0.0000` identically) gives the
following proton-tagged signal yield losses relative to `nominal`
([`femc_xq2_loss_summary.json`](../analysis/data/femc_descoping/femc_xq2_loss_summary.json)):

| Selection mode | State | Beam | Nominal selected MC | Nominal yield ($10\text{ fb}^{-1}$) | Conditional eff. | `remove_outer` loss | `half_plane` ($x>0$/$y<0$) loss | `remove_inner` loss |
|---|---|---|---:|---:|---:|---:|---:|---:|
| Offline fiducial ($\min p_{T,e} > 1.8\text{ GeV}$, $\|\Delta\eta_{ee}\| < 2.8$) | $\Upsilon(1\text{S})$ | `9×130` | 111,256 | 132.17 | 11.24% | **9.55%** | 21.12% | 32.25% |
| Offline fiducial | $\Upsilon(1\text{S})$ | `9×275` | 176,801 | 326.58 | 15.69% | **10.02%** | 23.21% | 34.72% |
| Offline fiducial | $\Upsilon(2\text{S})$ | `9×130` | 141,049 | 39.05 | 13.33% | **11.21%** | 25.54% | 39.31% |
| Offline fiducial | $\Upsilon(2\text{S})$ | `9×275` | 235,155 | 97.58 | 18.37% | **11.40%** | 26.96% | 41.02% |
| Offline fiducial | $\Upsilon(3\text{S})$ | `9×130` | 141,464 | 31.84 | 13.58% | **11.40%** | 26.25% | 40.51% |
| Offline fiducial | $\Upsilon(3\text{S})$ | `9×275` | 236,745 | 81.06 | 18.87% | **11.73%** | 28.25% | 43.11% |
| Unfiltered rematched acceptance | $\Upsilon(1\text{S})$ | `9×130` | 125,053 | 148.56 | 12.64% | **9.15%** | 24.01% | 38.47% |
| Unfiltered rematched acceptance | $\Upsilon(1\text{S})$ | `9×275` | 198,265 | 366.23 | 17.59% | **9.53%** | 25.86% | 40.70% |
| Unfiltered rematched acceptance | $\Upsilon(2\text{S})$ | `9×130` | 158,173 | 43.79 | 14.95% | **10.45%** | 28.16% | 45.38% |
| Unfiltered rematched acceptance | $\Upsilon(2\text{S})$ | `9×275` | 263,532 | 109.36 | 20.59% | **10.60%** | 29.41% | 46.88% |
| Unfiltered rematched acceptance | $\Upsilon(3\text{S})$ | `9×130` | 158,815 | 35.74 | 15.25% | **10.58%** | 28.83% | 46.56% |
| Unfiltered rematched acceptance | $\Upsilon(3\text{S})$ | `9×275` | 265,009 | 90.74 | 21.12% | **10.89%** | 30.55% | 48.72% |

### Kinematic mechanism in `(x_V, Q²)` and laboratory rapidity

In ePIC collisions ($9\text{ GeV}$ electron along $-\hat{z}$, $130$ or
$275\text{ GeV}$ proton along $+\hat{z}$ toward `fEMC`), the heavy-quarkonium
laboratory rapidity is tied directly to $x_V = (Q^2 + M_\Upsilon^2)/(W_{\gamma p}^2 + Q^2 - m_p^2)$:

$$
y_\Upsilon \simeq \ln\!\left(\frac{2 E_p \, x_V}{M_\Upsilon}\right).
$$

- **Large-$x_V$ / near-threshold photoproduction ($x_V \gtrsim 0.05$, $W_{\gamma p} \lesssim 45\text{ GeV}$):**
  Boosts the $\Upsilon$ forward into $y_\Upsilon > 1.2$, sending one or both
  decay leptons into the inner high-$\eta$ fEMC ($\eta_{\text{cl}} \ge 1.68$).
  Consequently, **`remove_inner` wipes out $79\%$–$100\%$ of selected
  $\Upsilon(1\text{S})$ events for $x_V \ge 0.05$ at `9×275`** (and $76\%$–$100\%$
  for $x_V \ge 0.10$ at `9×130`), eliminating EIC sensitivity to the
  near-threshold gluon gravitational form factor / trace-anomaly and large-$x$
  gluon GPD regime.
- **Outer-ring removal (`remove_outer`, $1.38 \le \eta_{\text{cl}} < 1.68$):**
  Produces only a modest, bounded $0\%$–$23\%$ acceptance dip across intermediate
  $x_V$ while preserving the entire high-$x_V$ / forward-$y_\Upsilon$ kinematic
  reach and losing only $9.6\%$–$11.7\%$ of integrated signal across all three
  $\Upsilon$ states.
- **Half-plane fEMC (`keep_xpos` / `keep_yneg`):** Because $34\%$–$41\%$ of
  fiducial proton-tagged $\Upsilon$ decays have `1` daughter in fEMC ($P = 0.5$)
  and $4.5\%$–$8.3\%$ have `2` back-to-back daughters in fEMC ($P \approx 0.02$),
  any half-plane descoping loses **$21.1\%$–$28.3\%$** of fiducial signal
  ($24.0\%$–$30.6\%$ unfiltered) — more than double the loss of `remove_outer`.

---

## 3. Full Signal + Bethe–Heitler mass fits and differential unfolding across fEMC scenarios

Combining the rematched $\Upsilon(1\text{S}, 2\text{S}, 3\text{S})$ signal with
the 4M-event weighted BH continuum under the spike-free offline daughter-fiducial
selection (`exp_quadratic`, $1.0\times\sigma_{\text{BH}}$,
[`femc_descoping_with_bh.json`](../analysis/data/femc_descoping/femc_descoping_with_bh.json))
yields:

| Working point (offline fiducial) | fEMC scenario | True $(N_{1\text{S}}, N_{2\text{S}}, N_{3\text{S}})$ | BH ($8$–$12\text{ GeV}$) | Fitted $N_{1\text{S}}$ (`68%` PL) | Fitted $N_{2\text{S}}$ (`68%` PL) | Fitted $N_{3\text{S}}$ (`68%` PL) | $1\text{S}$ `±2σ` $S/\sqrt{S+B}$ | Unfolded $1\text{S}$ $b_{p_T^2}$ ($\text{GeV}^{-2}$) |
|---|---|---|---|---|---|---|---:|---|
| `9×275` tagged, $2.5\text{ fb}^{-1}$ | `nominal` | $(81.6,\,24.4,\,20.3)$ | $844.4 \pm 18.2$ | $78.2\ [60.8,\,97.5]$ | $24.3\ [12.5,\,37.9]$ | $20.5\ [9.0,\,34.0]$ | **5.74** | $2.45^{+0.82}_{-0.76}$ (`PASS_CONDITIONAL`) |
| `9×275` tagged, $2.5\text{ fb}^{-1}$ | `remove_outer` | $(73.5,\,21.6,\,17.9)$ | $740.8 \pm 16.1$ | $70.1\ [53.9,\,88.4]$ | $19.9\ [9.1,\,32.4]$ | $17.2\ [6.8,\,29.6]$ | **5.48** | $2.44^{+0.86}_{-0.80}$ (`PASS_CONDITIONAL`) |
| `9×275` tagged, $2.5\text{ fb}^{-1}$ | `remove_inner` | $(53.3,\,14.4,\,11.5)$ | $350.5 \pm 7.8$ | $51.9\ [41.1,\,63.8]$ | $15.3\ [8.3,\,23.4]$ | $11.4\ [5.0,\,18.9]$ | 5.44 | $2.46^{+0.88}_{-0.82}$ (`±3σ`: `NOT_VALIDATED`) |
| `9×130` tagged, $1.0\text{ fb}^{-1}$ | `nominal` | $(13.2,\,3.9,\,3.2)$ | $152.7 \pm 7.2$ | $13.2\ [6.6,\,22.0]$ | $4.1\ [0.0,\,10.4]^*$ | $2.8\ [0.0,\,8.7]^*$ | **2.27** | — (`NO_FEASIBLE_SLOPE_BINNING`) |
| `9×130` tagged, $1.0\text{ fb}^{-1}$ | `remove_outer` | $(12.0,\,3.5,\,2.8)$ | $135.2 \pm 6.4$ | $11.8\ [5.7,\,20.1]$ | $3.6\ [0.0,\,9.5]^*$ | $2.4\ [0.0,\,8.0]^*$ | **2.17** | — (`NO_FEASIBLE_SLOPE_BINNING`) |
| `9×130` tagged, $1.0\text{ fb}^{-1}$ | `remove_inner` | $(9.0,\,2.4,\,1.9)$ | $77.3 \pm 3.6$ | $9.2\ [4.5,\,15.1]$ | $2.6\ [0.0,\,6.8]^*$ | $2.1\ [0.0,\,6.1]^*$ | 2.12 | — (`NO_FEASIBLE_SLOPE_BINNING`) |
| `9×130` tagged, $10.0\text{ fb}^{-1}$ | `nominal` | $(132.2,\,39.0,\,31.8)$ | $1,527.5 \pm 72.0$ | $131.9\ [107.8,\,158.3]$ | $40.6\ [24.4,\,58.8]$ | $28.0\ [13.2,\,44.6]$ | **7.17** | $2.81^{+0.77}_{-0.71}$ (`PASS_CONDITIONAL`) |
| `9×130` tagged, $10.0\text{ fb}^{-1}$ | `remove_outer` | $(119.5,\,34.7,\,28.2)$ | $1,351.6 \pm 63.8$ | $117.7\ [95.4,\,142.3]$ | $35.8\ [20.9,\,52.8]$ | $24.5\ [10.9,\,39.9]$ | **6.86** | $2.83^{+0.82}_{-0.75}$ (`PASS_CONDITIONAL`) |
| `9×130` tagged, $10.0\text{ fb}^{-1}$ | `remove_inner` | $(89.5,\,23.7,\,18.9)$ | $772.7 \pm 36.4$ | $91.7\ [75.4,\,109.4]$ | $26.0\ [15.5,\,38.0]$ | $21.4\ [11.7,\,32.5]$ | 6.71 | $2.80^{+0.87}_{-0.81}$ (`PASS_CONDITIONAL`) |
| `9×275` inclusive, $10.0\text{ fb}^{-1}$ | `nominal` | $(496.1,\,148.8,\,123.1)$ | $7,848.5 \pm 165.8$ | $473.7\ [419.6,\,531.0]$ | $139.5\ [103.7,\,177.8]$ | $127.8\ [93.0,\,165.5]$ | **12.72** | — |
| `9×275` inclusive, $10.0\text{ fb}^{-1}$ | `remove_outer` | $(445.7,\,131.6,\,108.6)$ | $6,927.0 \pm 146.7$ | $419.9\ [369.1,\,474.0]$ | $113.2\ [80.3,\,148.6]$ | $109.1\ [77.0,\,144.0]$ | **12.15** | — |
| `9×275` inclusive, $10.0\text{ fb}^{-1}$ | `remove_inner` | $(323.4,\,88.8,\,71.4)$ | $4,325.6 \pm 92.2$ | $319.4\ [284.6,\,355.9]$ | $93.2\ [70.0,\,118.2]$ | $81.4\ [59.6,\,104.7]$ | 11.55 | — |
| `9×130` inclusive, $10.0\text{ fb}^{-1}$ | `nominal` | $(320.5,\,95.7,\,77.8)$ | $4,196.9 \pm 197.6$ | $320.1\ [280.1,\,362.8]$ | $90.2\ [64.0,\,118.6]$ | $72.5\ [48.0,\,99.2]$ | **10.90** | — |
| `9×130` inclusive, $10.0\text{ fb}^{-1}$ | `remove_outer` | $(289.3,\,85.0,\,69.0)$ | $3,739.3 \pm 176.2$ | $288.4\ [250.9,\,328.5]$ | $80.7\ [56.2,\,107.3]$ | $65.3\ [42.4,\,90.4]$ | **10.40** | — |
| `9×130` inclusive, $10.0\text{ fb}^{-1}$ | `remove_inner` | $(222.5,\,60.9,\,48.5)$ | $2,601.2 \pm 122.5$ | $227.8\ [198.9,\,258.6]$ | $60.9\ [42.4,\,81.0]$ | $50.9\ [33.6,\,69.8]$ | 9.88 | — |

$^*$Zero-bounded (`LOWER_AT_ZERO`) profile-likelihood interval; all unstarred entries are `TWO_SIDED`.

### Key fEMC descoping conclusions

1. **Why the offline daughter-fiducial cut is essential before comparing fEMC
   options:** Without daughter kinematic cuts (`unfiltered`), $\sim 1,800$ of the
   $2,667$ proton-tagged BH events at `9×275` ($2.5\text{ fb}^{-1}$) are soft
   ($p_{T,e} \le 1.8\text{ GeV}$) or large-$|\Delta\eta_{ee}|$ forward BH
   electrons entering inner fEMC ($\eta_{\text{cl}} \ge 1.68$), artificially
   depressing unfiltered `nominal` $S/\sqrt{S+B}$ ($4.06$) below `remove_inner`
   ($5.39$). Applying $\min(p_{T,e^+}, p_{T,e^-}) > 1.8\text{ GeV}$ and
   $|\Delta\eta_{ee}| < 2.8$ in software removes that soft forward BH flood and
   100% of the `TFoam` pole spikes while keeping $89.2\%$ of the $\Upsilon$
   signal, restoring the physical significance hierarchy
   **`nominal` ($5.74$) $>$ `remove_outer` ($5.48$) $>$ `remove_inner` ($5.44$)**
   at every energy and selection.
2. **`remove_outer` is strongly favored over both `remove_inner` and half-plane
   descoping:** If fEMC descoping is required, masking the outer ring
   ($1.38 \le \eta_{\text{cl}} < 1.68$) while preserving the inner forward
   endcap ($\eta_{\text{cl}} \ge 1.68$) retains **$88.3\%$–$90.5\%$** of all
   three $\Upsilon$ states, preserves two-sided $>2\sigma$ $\Upsilon(2\text{S})$
   and $\Upsilon(3\text{S})$ mass peaks at $2.5\text{ fb}^{-1}$, keeps both
   `±2σ` and `±3σ` unfolded $\Upsilon(1\text{S})$ $p_T^2$ slopes in
   `PASS_CONDITIONAL` status ($b = 2.44^{+0.86}_{-0.80}\text{ GeV}^{-2}$ vs
   nominal $2.45^{+0.82}_{-0.76}\text{ GeV}^{-2}$), and protects the forward
   $y_\Upsilon > 1.2$ / high-$x_V$ near-threshold physics program. By contrast,
   `remove_inner` sacrifices $35\%$–$43\%$ of fiducial signal ($41\%$–$49\%$
   unfiltered), degrades the `9×275` `±3σ` slope to `NOT_VALIDATED`, and loses
   $76\%$–$100\%$ of high-$x_V$ events.

---

## 4. Reproducing the offline fiducial & fEMC descoping studies

```bash
# 1. Build all five denominator-preserving offline-fiducial & fEMC-masked signal and BH workspaces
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

# 3. Run the complete ECAL-rematched fEMC descoping + BH study & render 4-panel figure
python3 upsilon.py background femc --mass-toys 200 --diff-toys 400 --workers 2
```
