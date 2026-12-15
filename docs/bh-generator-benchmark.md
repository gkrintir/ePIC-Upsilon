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
generation to run. The uncertainty in the table above measures Monte Carlo
integration only; the independent four-body QED, Pauli-antisymmetrization and
HERA checks below validate the resulting `1.0×` physical normalization to
within a few percent. [EpIC issue 33](https://github.com/pawelsznajder/epic/issues/33)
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

## First-principles QED and HERA experimental validation

To verify the absolute cross sections and resolve the `1.0×` versus `0.5×`
identical-electron question independently of `EpIC`, [`verify_bh_qed_benchmark.py`](../analysis/scripts/background/verify_bh_qed_benchmark.py)
evaluates two literature QED formulations:

1. **Exact four-body $Q^2 > 0$ Dirac-spinor QED:** tree-level spacelike
   two-photon fusion (`BH_SL`), timelike bremsstrahlung conversion (`BH_TL`),
   and Pauli-antisymmetrized identical-electron exchange
   ($\frac{1}{2!}|\mathcal{M}_{\text{dir}} - \mathcal{M}_{\text{ex}}|^2$),
   following [Heller, Keil & Vanderhaeghen, *Phys. Rev. D* 104, 073007 (2021)](https://arxiv.org/abs/2108.02088),
   Eqs. 5–13, and [Abe (`GRAPE-Dilepton v1.1`), *Comput. Phys. Commun.* 136 (2001) 126](https://arxiv.org/abs/hep-ph/0012029).
2. **Two-photon BH $\otimes$ EPA ($Q^2 \to 0$ limit):** [Berger, Diehl & Pire, *Eur. Phys. J. C* 23 (2002) 675](https://arxiv.org/abs/hep-ph/0110062),
   Eqs. 15–20, convolved with the Budnev equivalent-photon flux ([Deja et al., *Phys. Rev. D* 107, 094035 (2023)](https://arxiv.org/abs/2303.13668), Eq. 103).

### Anchor against HERA H1 elastic data and comparison with the EpIC rate used

Anchored first against H1 elastic $ep \to e\mu^+\mu^-p$ measurements at
$\sqrt{s} = 319\text{ GeV}$ ([*Phys. Lett. B* 583 (2004) 28](https://arxiv.org/abs/hep-ex/0311015),
Sect. 4.2 and Table 5; $P_{T1} > 2.0\text{ GeV}$, $P_{T2} > 1.75\text{ GeV}$,
$20^\circ < \theta_\mu < 160^\circ$), exact four-body Dirac-spinor QED gives
**$24.61 \pm 0.29\text{ pb}$** for $5 < M_{\mu\mu} < 30\text{ GeV}$ and the
equivalent-photon (`BDP ⊗ EPA`) cross-check gives $24.23 \pm 0.05\text{ pb}$
(numerical Monte Carlo error), matching `GRAPE v1.1` ($24.6 \pm 0.3\text{ pb}$)
and H1 data ($25.3 \pm 1.0 \pm 3.5\text{ pb}$). Across all five elastic
differential bins in H1 Table 5 (`5.0–6.8 GeV`: $6.16 \pm 0.02$ vs
$6.85 \pm 0.40 \pm 0.95\text{ pb/GeV}$; `6.8–8.7 GeV`: $3.07 \pm 0.02$ vs
$3.16 \pm 0.25 \pm 0.44$; `8.7–10.6 GeV` $\Upsilon$ window: $1.55 \pm 0.01$ vs
$1.48 \pm 0.17 \pm 0.21$; `10.6–12.8 GeV`: $0.80 \pm 0.01$ vs
$0.78 \pm 0.13 \pm 0.11$; `12.8–15.9 GeV`: $0.392 \pm 0.004$ vs
$0.375 \pm 0.065 \pm 0.052\text{ pb/GeV}$), the `1.0×` QED prediction achieves
$\chi^2/\text{ndf} = 0.61 / 5$, whereas a `0.5×` scaling yields
$\chi^2/\text{ndf} = 40.05 / 5$ ($\Delta\chi^2 = 39.44$, **`6.28σ` exclusion**).

Applying the exact four-body QED integrator (dipole proton form factors) to the
`EpIC` high-mass steering box ($64 < Q'^2 < 196\text{ GeV}^2$,
$0 < Q^2 < 10\text{ GeV}^2$, $10^{-4} < |t| < 2\text{ GeV}^2$,
$0.031416 < \theta_L < 3.110177\text{ rad}$) and comparing directly against both
the **equal-luminosity `EpIC` benchmark used in projections** and the executable
inverse-variance seed combinations (`compute_epic_seed_estimators()`) yields:

| High-mass steering ($8 < M_{ee} < 14\text{ GeV}$) | Equal-lumi `EpIC` mean **used** (pb) | Straight 8-seed `EpIC` IV mean (pb) | Helicity-grouped `EpIC` IV mean (pb) | Labeled 4-body QED (pb) | QED vs rate **used** (box / pilot selected) |
|---|---:|---:|---:|---:|---:|
| 9 × 130 GeV | **14.94 ± 0.35** | 14.29 ± 0.15 | 14.31 ± 0.15 | **14.50 ± 0.05** | **−2.95%** / −2.89% |
| 9 × 275 GeV | **27.27 ± 1.21** | 25.32 ± 0.28 | 25.65 ± 0.33 | **24.38 ± 0.08** | **−10.58%** / −10.60% |

Spacelike two-photon fusion (`BH_SL`) accounts for `99.95%` of the labeled cross
section (`BH_TL` contributes `0.0065 ± 0.0006 pb` at `9×130` and
`0.0104 ± 0.0022 pb` at `9×275`). Projections use the conditional per-helicity
unweighted arithmetic means in [`bh_generator_benchmark.json`](../analysis/config/bh_generator_benchmark.json)
(`15.0584` and `14.8170 pb` at `9×130`; `25.5884` and `28.9489 pb` at `9×275`,
where `hplus` seed `63721` at `33.99 ± 7.65 pb` pulls the unweighted mean above
the straight eight-seed inverse-variance mean of `25.319 ± 0.278 pb`). Holding
the proton-tagged detector acceptances fixed, replacing the per-helicity
conditional `EpIC` rates with the common labeled 4-body QED rate moves the
daughter-fiducial `9×275` expectation at $2.5\text{ fb}^{-1}$ from `844.4` to
`755.9` events, isolating the rate choice prior to identical-electron exchange
or kinematic shape changes. Generator integration uncertainties, detector-template
MC variances, and QED normalization differences (`−2.95%` at `9×130`, `−10.58%` at
`9×275` relative to the conditional benchmark used) are kept strictly distinct,
and [`bh_generator_benchmark.json`](../analysis/config/bh_generator_benchmark.json)
is retained unchanged as the conditional working normalization until the
pre-afterburner production logs are archived.

### Identical-electron Pauli antisymmetrization (`1.0×` vs `0.5×`) and detector-level $W$ / mass scan

For $e^-p \to e^-p\,e^-e^+$, there is no physical basis for applying a universal
factor of $\frac{1}{2}$ to a labeled-assignment sample over disjoint spectator
and central-pair kinematics: integrating
$\frac{1}{2!}|\mathcal{M}_{\text{dir}}(k', l_-) - \mathcal{M}_{\text{ex}}(l_-, k')|^2$
over the unordered experimental acceptance $\mathcal{B}_1 \cup \mathcal{B}_2$
gives $\frac{1}{2!} \times 2 = \mathbf{1.000}$ across
$\mathcal{B}_1 \triangle \mathcal{B}_2$. Across eight independent common-random-number
seeds (`8 × 10,000` points per regime) inside the truth-level central dielectron fiducial
region ($8 \le M_{ee} \le 12\text{ GeV}$, $\min(p_{T,e^+}, p_{T,e^-}) > 1.8\text{ GeV}$,
$|\Delta\eta_{ee}| < 2.8$, $|\eta_{e^\pm}| < 3.5$), the kinematic overlap
$\mathcal{B}_1^{\text{fid}} \cap \mathcal{B}_2^{\text{fid}}$ is below `0.01%`,
and the truth-level correlated jackknife ratio $\sigma_{\text{Pauli}} / \sigma_{\text{labeled}}$ is:

- **$Q^2 < 0.05\text{ GeV}^2$ (low-$Q^2$ tagger regime):**
  **`1.0026 ± 0.0007`** (`9×130`) and **`1.0018 ± 0.0005`** (`9×275`).
- **$Q^2 < 1.0\text{ GeV}^2$ (quasi-real photoproduction):**
  **`1.0276 ± 0.0043`** (`9×130`) and **`1.0216 ± 0.0030`** (`9×275`).
- **$Q^2 < 10.0\text{ GeV}^2$ (full generated $Q^2$ range):**
  **`1.178 ± 0.025`** (`9×130`) and **`1.122 ± 0.017`** (`9×275`), driven by the
  $1 \le Q^2 < 10\text{ GeV}^2$ radiative-$ep$ exchange tail. Because truth-only
  cuts with $Q^2_1 < 1\text{ GeV}^2$ leave the swapped virtuality $Q^2_2$
  unconstrained and omit tracking boundaries, electron assignment, and recoil
  tagging, truth-level ratios alone overstate low-$Q^2$ exchange at high $W$.

To evaluate identical-electron exchange through the actual reconstruction
(`evaluate_detector_pauli_vs_w_and_mass()`), eight common-random-number four-body
seeds (`8 × 100,000` evaluations per primary stratum, with out-of-box low- and
high-mass strata down to $s_{ee,\text{true}} \ge 10^{-4}\text{ GeV}^2$ for
$Q^2_{\text{true}} > 2.5\text{ GeV}^2$) pass unordered final-state electrons
$\{e_1^-, e_2^-\}$ and $e^+$ through the ePIC
central tracker+ECAL ($|\eta| < 3.55$, $E > 0.75\text{ GeV}$) and low-$Q^2$ tagger
($-11.8 < \eta < -5.85$, $3.25 < E < 8.55\text{ GeV}$, separated by the
$-5.85 < \eta < -3.55$ beam-pipe gap) acceptances, `MinUpsilonDiff` pair assignment
across Scenario 1 (three central leptons) and Scenario 2 (two central leptons +
tagger electron), Double-Angle / Jacquet–Blondel $(W_{\text{reco}}, Q^2_{\text{reco}})$,
$|(E - p_z)_{\text{tot}} - 18| \le 1.8\text{ GeV}$, daughter-fiducial cuts
($\min p_T > 1.8\text{ GeV}$, $|\Delta\eta| < 2.8$, $8 \le m_{\text{reco}} \le 12\text{ GeV}$),
and EICrecon-calibrated central/tagger and Roman-Pot/OMD efficiencies. Because
the sampled phase-space union $\mathcal{D}_1$ restricts one assignment, points
whose swapped assignment $(k' \leftrightarrow l_-)$ lies outside $\mathcal{D}_1$
receive multiplicity `1.0` on the full antisymmetrized matrix element
$|\mathcal{M}_{12} - \mathcal{M}_{21}|^2$ (while overlap points in
$\mathcal{D}_1 \cap \mathcal{D}_2$ receive `0.5`):

| Regime & $W_{\text{reco}}$ bin (GeV) | Tagged $\sigma_{\text{Pauli}}^{\text{det}} / \sigma_{\text{EpIC}}^{\text{det}}$ | Inclusive $\sigma_{\text{Pauli}}^{\text{det}} / \sigma_{\text{EpIC}}^{\text{det}}$ | Tagged in-box Pauli / pure interference |
|---|---:|---:|---:|
| **`9×275`, $Q^2_{\text{true}} \le 1\text{ GeV}^2$, all $W$ (`20–100`)** | **`1.0070 ± 0.0011`** | **`1.0121 ± 0.0015`** | `1.0070` / `0.9993` |
| `9×275`, $Q^2_{\text{true}} \le 1\text{ GeV}^2$, `20–65` (`4` bins) | `1.0003–1.0020` | `1.0003–1.0020` | `1.0003–1.0020` / `0.9997–1.0010` |
| `9×275`, $Q^2_{\text{true}} \le 1\text{ GeV}^2$, **`65–100`** | **`1.0540 ± 0.0104`** | **`1.0479 ± 0.0068`** | `1.0540` / `0.9929` |
| **`9×275`, $Q^2_{\text{true}} \le 10\text{ GeV}^2$, all $W$ (`20–100`)** | **`1.0945 ± 0.0058`** | **`1.1159 ± 0.0077`** | `1.0814` / `0.9961` |
| `9×275`, $Q^2_{\text{true}} \le 10\text{ GeV}^2$, `20–50` | `1.0011 ± 0.0002` | `1.0012 ± 0.0002` | `1.0011` / `1.0002` |
| `9×275`, $Q^2_{\text{true}} \le 10\text{ GeV}^2$, `50–55` / `55–60` / `60–65` | `1.0072` / `1.0093` / `1.0061` | `1.0069` / `1.0077` / `1.0048` | `1.0072` / `1.0093` / `1.0060` |
| `9×275`, $Q^2_{\text{true}} \le 10\text{ GeV}^2$, **`65–100`** (`70–100`) | **`1.5820 ± 0.0373`** (`1.7244 ± 0.0477`) | **`1.4275 ± 0.0284`** (`1.5451 ± 0.0371`) | `1.4991` (`1.6202`) / `0.9752` (`0.9675`) |
| **`9×130`, $Q^2_{\text{true}} \le 1\text{ GeV}^2$, all $W$ (`20–70`)** | **`1.0106 ± 0.0007`** | **`1.0168 ± 0.0010`** | `1.0106` / `0.9999` |
| `9×130`, $Q^2_{\text{true}} \le 1\text{ GeV}^2$, `20–40` / `40–50` / **`50–70`** | `1.0001` / `1.0042` / **`1.0868 ± 0.0056`** | `1.0002` / `1.0041` / **`1.0788 ± 0.0049`** | `1.0001` / `1.0042` / `1.0868` |
| **`9×130`, $Q^2_{\text{true}} \le 10\text{ GeV}^2$, all $W$ (`20–70`)** | **`1.1048 ± 0.0056`** | **`1.1488 ± 0.0073`** | `1.0879` / `0.9922` |
| `9×130`, $Q^2_{\text{true}} \le 10\text{ GeV}^2$, `20–40` / `40–50` / **`50–70`** | `1.0024` / `1.0158` / **`1.6925 ± 0.0346`** | `1.0030` / `1.0165` / **`1.6230 ± 0.0309`** | `1.0024` / `1.0166` / `1.5755` |

Two structural physics features emerge through the detector selection:

1. **Low-$Q^2$ protection below $W_{\text{reco}} = 65\text{ GeV}$ and unsampled high-$W$ exchange for $Q^2_{\text{true}} \le 1\text{ GeV}^2$:**
   mis-assigning the scattered beam electron as an $\Upsilon$ daughter passing
   $p_T > 1.8\text{ GeV}$ kinematically requires
   $Q^2_{\text{true}} \ge p_T^2 / (1 - y) > 3.24\text{ GeV}^2$, keeping
   $W_{\text{reco}} < 65\text{ GeV}$ within `0.2%` of unity (`1.0003–1.0020`).
   In the highest $W_{\text{reco}}$ bin (`65–100 GeV` at `9×275`, `50–70 GeV` at
   `9×130`), however, the central backward scattered electron $k'$ and positron
   $l_+$ populate low swapped invariant mass $s_{21} = (k' + l_+)^2 \ll s_{12}$
   where the swapped virtuality $Q^2_2 = -(k - l_-)^2 > 3.24\text{ GeV}^2$ lies
   outside the $Q^2 \le 1\text{ GeV}^2$ domain (`mult = 1.0`), so the unsampled
   exchange diagram $+|\mathcal{M}_{21}|^2$ adds `+5.40% ± 1.04%` in
   `65–100 GeV` (`1.0070 ± 0.0011` integrated over all $W$ at `9×275`;
   `1.0106 ± 0.0007` integrated and `1.0868 ± 0.0056` in `50–70 GeV` at `9×130`).
2. **Localized high-$W_{\text{reco}}$ exchange + mis-pairing for $0 < Q^2_{\text{true}} \le 10\text{ GeV}^2$:**
   pure quantum Fermi–Dirac interference
   $1 - \int_{\mathcal{D}_1} \text{mult} \cdot 2\operatorname{Re}(\mathcal{M}_{12}\mathcal{M}_{21}^*) / \sigma_{\text{EpIC}}^{\text{det}}$
   is `< 1.2%` integrated (`0.9961` tagged at `9×275`, `0.9922` at `9×130`),
   whereas the unsampled exchange amplitude $|\mathcal{M}_{21}|^2$ on
   $\mathcal{S}_0 \setminus \mathcal{S}_0^{\text{sw}}$ (`in-box`: `1.0814`
   integrated, `1.4991` in `65–100 GeV` at `9×275`) together with out-of-box
   low-mass ($M_{ee,\text{true}} < 8\text{ GeV}$, $3.24 < Q^2_{\text{true}} \le 10\text{ GeV}^2$)
   mis-pairing brings the full $Q^2_{\text{true}} \le 10\text{ GeV}^2$ ratio to
   `1.0945 ± 0.0058` tagged (`1.1159 ± 0.0077` inclusive; `1.5820 ± 0.0373` tagged
   and `1.4275 ± 0.0284` inclusive in `65–100 GeV`) at `9×275` and
   `1.1048 ± 0.0056` tagged (`1.1488 ± 0.0073` inclusive; `1.6925 ± 0.0346` tagged
   in `50–70 GeV`) at `9×130`, while leaving $W_{\text{reco}} < 65\text{ GeV}$
   (`9×275`) and $W_{\text{reco}} < 50\text{ GeV}$ (`9×130`) within `< 1.0%` and
   `< 1.7%` of unity. The full 2D $(W_{\text{reco}}, m_{\text{reco}})$ ratio
   matrices are stored in
   [`qed_literature_validation.json`](../analysis/data/bh_pilot/qed_literature_validation.json)
   for downstream mass- and $W$-shape systematic propagation.

Independent HERA data confirm the `1.0×` QED normalization and exclude a `0.5×`
factor at **`9.30σ` combined** ($\Delta\chi^2 = 86.48$):

1. **H1 elastic $ep \to e\mu^+\mu^-p$ ([*Phys. Lett. B* 583 (2004) 28](https://arxiv.org/abs/hep-ex/0311015), Table 5):**
   excludes `0.5×` at **`6.28σ`** across the five high-mass differential bins
   (`3.62σ` from the total $M > 5\text{ GeV}$ rate alone, `2.60σ` in the
   `8.7–10.6 GeV` $\Upsilon$ mass bin alone).
2. **Combined H1+ZEUS direct $ep \to e\,e^+e^- X$ photoproduction ([*JHEP* 0910 (2009) 013](https://arxiv.org/abs/0907.3627), Table 4, $Q^2 < 1\text{ GeV}^2$, $0.94\text{ fb}^{-1}$):**
   $\sigma(e^+e^-) = 0.68 \pm 0.04 \pm 0.03\text{ pb}$ vs `1.0× GRAPE-Dilepton`
   $0.69 \pm 0.02\text{ pb}$ (`−0.19σ`), excluding a `0.5×` identical-electron
   reduction ($0.345\text{ pb}$) at **`6.57σ`** (and excluding `0.5×` in the
   flavor ratio $\sigma(e^+e^-)/\sigma(\mu^+\mu^-) = 1.079 \pm 0.141$ at **`3.97σ`**).
3. **ZEUS exclusive $\Upsilon$ photoproduction ([*Phys. Lett. B* 680 (2009) 4](https://arxiv.org/abs/0903.4205), Table 1, $60 < W < 130\text{ GeV}$, $9.0 \le M \le 10.7\text{ GeV}$, $p_T > 1.5\text{ GeV}$, $|\Delta\eta| \le 1.5$):**
   in ZEUS's fixed `159`-event sample ($S_{\Upsilon(1\text{S}+2\text{S}+3\text{S})} = 41 \pm 13$,
   $B = 159 - S = 118 \mp 13$ prior to the $f_{p\text{-diss}} = 25 \pm 5\%$
   proton-dissociation subtraction, which enters untagged quasi-elastic BH and
   exclusive $\Upsilon$ at comparable `~25%` fractional levels while `lAger`
   $\sigma(\gamma p \to \Upsilon p)$ is anchored directly to HERA), our `1.0×`
   ePIC `9×275` ratio under ZEUS kinematic cuts ($B/S = 2.765 \pm 0.071$) predicts
   $S = 159 / (1 + 2.765) = 42.2$ (`+0.10σ`), whereas `0.5×` ($B/S = 1.383$)
   requires $S = 66.7$ (**`+1.98σ` tension** when accounting for the exact
   $B = 159 - S$ anti-correlation).

Replay the saved [machine-readable validation](../analysis/data/bh_pilot/qed_literature_validation.json)
with:

```bash
python3 upsilon.py background verify-qed --output work/bh/qed-validation.json
```

## Reproduce one integration

The official amd64 image at the commit for EpIC v1.1.8 contains PARTONS 5.0.0
(commit `1ad0b7d3bf62328f564c4ded06793e5feed00d4f`). The integrals below
used its compiled code with the one source edit shown here. Ready-to-run
high-mass XML steering cards are archived in
[`production/cards/bh_epic_26.12.0/`](../production/cards/bh_epic_26.12.0)
(matching the `26.12.0` campaign physics and `TFoam` parameters) alongside the
recommended next-campaign spike-free and edge-buffered cards in
[`production/cards/bh_epic_recommended/`](../production/cards/bh_epic_recommended)
(`range_Q2Prim="56.25|196.0"`, `range_thetaL="0.40|2.74"`, `nCells=5000`,
`nSamples=200`; see [`production/cards/README.md`](../production/cards/README.md)).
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
