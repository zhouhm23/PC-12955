# Matched comparisons and instantaneous shear response

**The published central values do not coincide under either matching convention tested.** The mismatch depends on the observable. At the channel plane nearest $y^+=191$, the ratio involving stretching is about 7% above both interpolated references. The fourth ratio is close to the homogeneous shear calculation and about 7.5% below the isotropic reference. The level of agreement depends on wall distance. No equivalence margin was specified, and these data cannot adjudicate universality to arbitrary precision.

![Comparisons and shear contributions](response.png)

The upper row compares published channel measurements [C], the local interpolation of [H] and new shearing-box results. Lines interpolate limited ranges of measured central values. The lower row uses new channel samples from JHTDB and the same two simulated boxes. Bars show block standard deviations divided by the square root of the number of blocks, without an independence assumption for significance testing. No error bars are inferred for the published points. A and B denote the two 192-cubed calculations in increasing Reynolds number.

## Matching

All entries are triples in the order $R_2,R_3,R_4$. Interpolate each ratio separately in log-log coordinates between the surrounding cases of that flow. At each location the Reynolds number comes from Fig. 1(b) of [C]. The labels cover the log region and the broader Reynolds plateau. The last two planes should not be used to define a strict log layer.

| $y^+$ | $Re_\lambda$ | Channel | Homogeneous shear | HIT |
|---:|---:|---|---|---|
|191|142.0|1.671, .2351, 6.583|1.693, .2195, 6.652|1.716, .2181, 7.114|
|255|149.1|1.675, .2343, 6.729|1.697, .2195, 6.719|1.717, .2188, 7.158|
|383|154.2|1.685, .2347, 6.971|1.700, .2195, 6.766|1.719, .2193, 7.189|
|511|151.8|1.688, .2345, 7.092|1.698, .2195, 6.744|1.718, .2191, 7.175|

The second matching variable is strain flatness $F=I_1/\langle X\rangle^2$. In HIT this equals $7/15$ of longitudinal derivative flatness by [H], Eq. (5.24). We make no such substitution in anisotropic flow. For the channel we fit the logarithmic ticks of Figs. 7(a) and 8(a) of [C] independently and pair their last ten vertices. Reconstructing the ratios from Fig. 8(a) recovers Fig. 8(b) within 0.0071, 0.00088 and 0.025 respectively. Perturbing both vertical coordinates by up to 0.10 point gives a multiplicative factor up to 1.030 in F at fixed axes. At 191, 255, 383 and 511, F is approximately 2.691, 2.726, 2.842 and 3.027. Matching the HIT central values on F leaves $R_3$ offsets of +7.8%, +7.1%, +6.4% and +5.0% and $R_4$ offsets of −7.5%, −5.9%, −4.1% and −4.8%. The first two F values are near the lower limit of the HIT data. The two homogeneous shear runs have F of 2.414 and 2.505, so a three-flow match on F would require extrapolation and is omitted.

## Why the mixed ratios respond weakly

The [derivation](METHODS.md) gives the direct and pressure-corrected contributions $c_i$ to the logarithmic rates of the ratios per unit shear strain. A zero rate would mean equal fractional numerator and denominator responses. Each row reports the same samples before and after including rapid pressure.

| Case | $Re_\lambda$ | Direct $c_2,c_3,c_4$ | Including rapid pressure |
|---|---:|---|---|
| A |135.55|−.0153, −.2282, −.0223|−.0117, −.0213, +.0191|
| B |156.03|−.0109, −.2175, −.0183|−.0089, −.0207, +.0263|
| Coarser A |151.69|−.0137, −.2464, −.0239|−.0130, −.0404, +.0173|

In A, the direct fractional responses of $I_1$ and $I_2$ are 0.3862 and 0.3709. They nearly cancel in the ratio. The direct response of $I_3$ is only 0.1581, leaving a large negative difference. Rapid pressure brings the two relevant rates to 0.3448 and 0.3235. This cancels about 91% of the direct difference in A and 90% in B. The same direct tendency is visible on all five sampled channel planes, where $c_3$ ranges from −0.33 to −0.18. The channel pressure correction is unmeasured.

For $I_4$ the rapid pressure contributes exactly zero in the numerator, while reducing the denominator's rate. This reverses the sign of the ratio response in both fine-grid runs. In both runs the corrected contribution to the fractional rate of $V$ is positive (0.052 and 0.059) while that of $a^2$ is negative. This gives a dynamical distinction between two terms in the identity $R_4=a^2+V$ and complements the measured finite-Reynolds trends in [README.md](README.md). It does not explain the sign of a stationary difference by itself. Nonlinear transport, slow pressure, forcing and dissipation can balance these terms.

## Evidence limits

The energy residuals relative to integrated dissipation are 0.101%, 0.120% and 0.142% for A, B and coarser A. The corresponding average nominal resolution measures are 1.76, 1.45 and 1.33. The coarse and fine runs differ in achieved Reynolds number. The spans across blocks are substantial, particularly in B, where the first block gives 190 and the last 146. Both the Reynolds interpolation and the switch amplitudes are descriptive finite-window estimates. A statistically equilibrated ensemble with a resolution study is needed for accurate asymptotic values.

The new JHTDB sample is much smaller than the published one. At the nominal 255 plane it gives 1.703, .224 and 6.447. At 511 it gives 1.833, .227 and 7.598. These variations warn against interpreting the small central-value offsets as statistically resolved. The direct channel $c_4$ estimates vary in sign and are comparable to or smaller than their block scatter divided by the square root of ten. All variants and block estimates are in [analysis.txt](analysis.txt). The conclusions are a finite comparison and a measured mechanism for instantaneous response, leaving a full stationary attribution open.

