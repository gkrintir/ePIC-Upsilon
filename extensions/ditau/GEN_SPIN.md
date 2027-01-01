# Do the two generated pion directions retain a τ-spin correlation?

**Yes.** In the original afterburned generator events, a pion emitted forward in the rest frame of one τ tends to be paired with a pion emitted forward in the other. Backward–backward pairs are also enhanced. The mean product of the signed angular cosines is **0.0965 ± 0.0030 at 9×130** and **0.0867 ± 0.0030 at 9×275**. Unrelated pairs drawn from the same runs give a mean near zero. The two 9×275 optics reproduce the same result and count as one statistical comparison.

This checks a single longitudinal two-spin observable in the clean $\pi\nu\times\pi\nu$ decay. Both pion directions and both τ rest frames come from the source, before detector transport. The test requires no displaced vertex, PID or reconstruction. The [generator guide](GEN_GUIDE.md) gives the complementary checks of lifetime, branching and kinematics.

## Selection and measured moments

We read the original HepMC3 inputs for all ten published runs per setting, one million source entries per setting. The [archive census](GEN_ARCHIVE.md) describes the validated sample. Require one status-2 τ of each sign with a common production vertex. Each τ must be the only incoming particle at its own decay vertex, with precisely the two outgoing status-1 particles $\tau^-\to\pi^-\nu_\tau$ and $\tau^+\to\pi^+\bar\nu_\tau$. Additional decay photons, neutral pions, secondary pions and intermediate resonances fail this definition. There are no angular, momentum or detector cuts and each selected source entry contributes one pair with unit weight.

Define $x=\cos\theta_-$ and $y=\cos\theta_+$. Boost the event to the τ-pair rest frame. For **each charge separately**, take its τ flight direction in that frame as the positive axis. Boost the corresponding pion along that axis into its parent τ rest frame and project its unit three-momentum onto the axis. The two axes therefore point in opposite directions. **Apply no additional sign to the positive pion.** The implementation uses invariant four-vector products equivalent to this sequence of Lorentz boosts. A test checks both signed directions after an additional non-collinear boost of the entire event.

| Source setting | Direct πν pairs | Mean x | Mean y | Mean xy | Covariance of x and y | Pearson correlation |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 9×130 | 11,717 | +0.00574 ± 0.00537 | +0.01206 ± 0.00532 | +0.09653 ± 0.00297 | +0.09646 ± 0.00297 | +0.28799 ± 0.00840 |
| 9×275 high acceptance | 11,912 | −0.00903 ± 0.00526 | −0.00056 ± 0.00532 | +0.08669 ± 0.00297 | +0.08668 ± 0.00296 | +0.26012 ± 0.00851 |
| 9×275 high divergence | 11,912 | −0.00903 ± 0.00526 | −0.00056 ± 0.00532 | +0.08669 ± 0.00297 | +0.08668 ± 0.00296 | +0.26012 ± 0.00851 |

Uncertainties are one MC standard error across events within that setting. The product uses the sample standard deviation of $xy$ divided by $\sqrt{N}$. Covariance and Pearson correlation use the event-level influence function with the marginal means and variances estimated from the same events. Each setting conditions on its selected sample size. The paired optics must not be pooled.

![Signed pion angle residuals at generator level for three optics settings](gen_validation/pion_spin.png)

Each panel shows the observed counts in 12×12 bins minus the product of the two measured marginal distributions, in units of the square root of the expected bin count. The panels share a scale. The bin-wise residuals are descriptive and correlated. The unbinned comparison below also preserves run membership.

## Pairing control

Within each original run, keep all minus-leg angles and uniformly permute the plus-leg angles. This preserves both charge-separated distributions, run composition and sample size while removing the same-event association. The exact expectation of the shuffled mean product in a run is $\bar x\bar y$. Its exact variance under a random permutation is $v_xv_y/(n-1)$ for marginal variances defined with divisor $n$. Combine run means with weights $n/N$ and their variances with squared weights. A unit test enumerates all permutations of a small two-run fixture to check these expressions.

| Source setting | Expected shuffled mean xy | Shuffled standard deviation | Observed excess in shuffled SD |
| --- | ---: | ---: | ---: |
| 9×130 | +0.000267 | 0.003093 | 31.1 |
| 9×275 high acceptance | +0.000084 | 0.003053 | 28.4 |
| 9×275 high divergence | +0.000084 | 0.003053 | 28.4 |

Both independent source settings retain a clear positive association after accounting for their marginal means. Every one of the ten runs has a positive observed mean product. The run means range from 0.0837 to 0.1189 at 9×130 and from 0.0723 to 0.0991 at 9×275. The quoted distances are standardized moments of the permutation distribution. No tail probability is assigned, and the paired optics share the same events.

## What a pure vector current would predict

For a pointlike vector current at Born level with unpolarized incoming relativistic $e^+e^-$, equal τ masses, complete angular coverage and ideal two-body weak pion analyzers, [Ehatäht et al., Eqs. (2.15), (2.16) and (4.4)](https://doi.org/10.1103/PhysRevD.109.032005) give the angular spin density and its connection to polarimeter vectors. Use the common flight axis in that paper and integrate its longitudinal numerator $s(1+\cos^2\vartheta)-4m_\tau^2\sin^2\vartheta$ and unpolarized denominator $s(1+\cos^2\vartheta)+4m_\tau^2\sin^2\vartheta$ over $d\cos\vartheta$. For our own-flight axes one spin projection reverses. The raw pion analyzing powers for opposite τ charges also have opposite signs. These two signs cancel in the pion product. The normalized longitudinal angular distribution then gives

$$
\langle xy\rangle_\mathrm{vector} = \frac{1}{9}\frac{s-2m_\tau^2}{s+2m_\tau^2}.
$$

The $1/9$ is the product of the two angular second moments $\int_{-1}^{1}u^2\,du/2=1/3$. Evaluating at the generated pair and τ masses gives **+0.09647** in each setting. At 9×130 the difference is +0.00007, well within the MC error. At 9×275 the difference is −0.00978, about **3.3 MC standard errors below** this idealized value. The latter is one discrepancy shared by both optics.

This benchmark describes a specified pure-vector, full-angle model. These source files describe exclusive ep production and do not identify a verified spin card, polarization transfer or radiative treatment for a quantitative comparison at this precision. The pion test establishes that the source carries a same-event longitudinal correlation of the expected sign. It does not establish the origin of the 9×275 difference, the full spin-density matrix, an entanglement measurement, the decayer identity, or the spin response after detector selection. For a precision spin analysis, recover the production and decay settings, compare the longitudinal and transverse terms in bins of production angle and kinematics, and test the same observables after acceptance.

## Reproduce

The [receipt](gen_validation/pion_spin.json) contains per-setting and anonymous run aggregates. It records counts, charge-resolved moments, pairing results and binned angular counts. The run rows are sorted by selected count. From the repository root, set the shell array `sources` to the local copies of the thirty validated generator files, then run

```bash
python -m extensions.ditau.gen_spin "${sources[@]}" --jobs 3 \
  --out work/gen-spin/pion_spin.json --plot work/gen-spin/pion_spin.png
python -m pytest -q tests/test_ditau_gen_spin.py
```

Use only runs 0–9 listed in the census. The reader rejects basenames outside the pinned catalogue. For a smaller reproducible check, pass run 0 from each setting. The checked-in receipt and plot use all ten runs.
