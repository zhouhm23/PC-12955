# PC-12955 | What matching the Taylor Reynolds number leaves unexplained

Partial solution for [Physics Commons PC-12955](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12955), Fluid dynamics. This study combines published DNS, new sampling of the Johns Hopkins channel database and new shearing-box simulations. The problem is evaluated by expert review. [Three-flow results and shear response](RESULTS.md) | [Methods](METHODS.md)

At three channel planes with streamwise Taylor Reynolds numbers between 149 and 155, the fourth ratio increases with wall distance even as the Reynolds number turns over. A monotone function of that Reynolds number alone misses at least one reported ratio by 0.060 or more. A local isotropic interpolation accounts numerically for only 4.6% of the endpoint increase. The mixed ratios vary little within the channel, yet the stretching ratio sits about 7% above the matched isotropic estimate.

## Evidence and reconstruction

Use the fluctuation gradient $A_{ij}=\partial_j u'_i$, $S=(A+A^T)/2$, $X=\mathrm{tr}(S^2)$, $Z=|\omega|^2$, $Y=|S\omega|^2$. Write $R_i=I_i/I_1$, where $(I_1,I_2,I_3,I_4)=\langle(X^2,XZ,Y,Z^2)\rangle$. All means refer to one flow and, in the channel, one plane.

[C] Pumir, Xu & Siggia, [JFM 804 (2016)](https://doi.org/10.1017/jfm.2016.529), §§2, 3, 5.2. Figures 1(b) and 8(b) report the same 20 wall locations. I paired the vertices by wall distance (maximum mismatch below 0.02 wall units), using the streamwise definition $Re_\lambda=\langle (u'_1)^2\rangle/(\nu\sqrt{\langle(\partial_x u'_1)^2\rangle})$. The plotted ordinates in the second panel are $3R_2,10R_3,R_4$. I used all vertices in the authors' Reynolds-number plateau $200\le y^+\le650$ at $Re_\tau\simeq1000$. The outer points may extend beyond a narrower definition of the logarithmic layer. The full profile is in channel.csv. The paper reports consistency of homogeneous shear at about 145 with the channel but supplies no separate numerical triple there.

[H] Buaria & Pumir, [JFM 1034 (2026)](https://doi.org/10.1017/jfm.2026.11494), Fig. 12(a), Table 5 and Eqs. (7.11–12). Measure gradients in inverse Kolmogorov times. Read $A_2=\langle(2X)^2\rangle$ and $B_2=\langle Z^2\rangle$ from vector marker centres, fitting the log ordinate to the six labelled ticks 4 through 14. The table gives $W=\langle Y\rangle$ and $H=\langle\omega^T H^I\omega\rangle$ for the isotropic pressure Hessian $H^I=(Z-2X)\mathbf{1}/6$ in homogeneous isotropic turbulence (HIT). Thus

$$
C_2=\langle 2XZ\rangle=B_2-6H,\qquad
(R_2,R_3,R_4)=(2C_2,4W,4B_2)/A_2.
$$

This inversion recovers the mixed moment without assuming isotropic alignment. It uses the HIT pressure convention only on HIT data. Both sources report finite-sample estimates. Combining the figure and table assumes comparable sampling at each nominal Reynolds number.

| Flow | $y^+$ | $Re_\lambda$ | $R_2$ | $R_3$ | $R_4$ |
|---|---:|---:|---:|---:|---:|
| HIT | – | 140 | 1.715 | .2179 | 7.102 |
| HIT | – | 240 | 1.737 | .2257 | 7.603 |
| HIT | – | 390 | 1.735 | .2307 | 7.762 |
| HIT | – | 650 | 1.750 | .2334 | 7.940 |
| HIT | – | 1300 | 1.751 | .2363 | 8.044 |
| Channel | 255 | 149.06 | 1.675 | .2343 | 6.729 |
| Channel | 383 | 154.19 | 1.685 | .2347 | 6.971 |
| Channel | 511 | 151.82 | 1.688 | .2345 | 7.092 |

![Matched comparison with distinct vertical scales](comparison.png)

## What can be ruled out

Order the channel data by Reynolds number. The sequence for $R_4$ is 6.729, 7.092, 6.971. Any nondecreasing fit has maximum absolute error at least half the last drop, 0.0601. For a nonincreasing fit the first and last values alone give a lower bound of 0.1212. This deterministic test concerns the published central values. It permits a nonmonotone relation and says nothing about statistical significance. Linear interpolation of both profiles in wall distance between the first two planes gives 6.860 at the third plane's Reynolds number, versus 7.092 observed there. That comparison depends on interpolation.

For each ratio interpolate linearly in log ratio against log Reynolds number between the bracketing HIT cases 140 and 240. In wall order the channel offsets relative to that reference are approximately (−2.5%, +7.1%, −6.0%), (−2.0%, +7.0%, −3.0%) and (−1.8%, +7.0%, −1.2%). The HIT prediction changes by 0.0166 in $R_4$ against 0.3625 observed. A single power law through the channel endpoints needs exponent 2.86 against 0.127 locally in HIT. Across all five HIT points descriptive log slopes are 0.009, 0.035 and 0.053. These are finite-range fits, with over half the HIT increase in $R_4$ already occurring by 240. The historical comparison to a value near 8 in [C] overstates the gap at 150.

## A decomposition of the fourth moments

Let $a=\langle XZ\rangle/\langle X^2\rangle$, $g=\langle Y\rangle/\langle XZ\rangle$ and $V=\langle(Z-aX)^2\rangle/\langle X^2\rangle$. Orthogonality to $X$ gives exactly

$$
R_2=a,\qquad R_3=ag,\qquad R_4=a^2+V.
$$

Here $a$ is the least-squares coefficient through the origin. The factor $g$ averages $|S\hat\omega|^2/X$ with weight $XZ$. It captures both alignment and eigenvalue shape. In the channel $a$ rises 0.78% while $g$ falls from 0.13988 to 0.13891, leaving a 0.09% net change in $R_3$. This cancellation is small enough to be sensitive to digitisation. By contrast $V$ grows by 0.3184, accounting algebraically for 87.8% of the increase in $R_4$. In HIT from 140 to 1300 it accounts for 86.7%. Thus the changing part is predominantly enstrophy left over after linear prediction from strain intensity. This residual includes nonlinear dependence as well as scatter. The percentages are decompositions of differences, not causal fractions.

## Navier–Stokes interpretation and a limit on attribution

Put $Q=\mathrm{tr}(A^2)=X-Z/2$. Direct expansion yields $D=\langle Q^2\rangle/I_1=1-R_2+R_4/4$. Equivalently $4D=V+(a-2)^2$. Across the channel endpoints $D$ rises from 1.0074 to 1.0849. The term $4\Delta D$ contributes 0.3100 of the 0.3625 increase. This is a second expression for the same change.

For a parallel mean $U(y)e_1$ let $M=U'e_1e_2^T$, $G=U'$ and $D_t$ follow the total flow. Differentiating the fluctuation equation with stationary mean gives

$$
D_t A=-A^2-MA-AM-u'_2 M'-\nabla\nabla p'+\nu\Delta A+F,
$$

where $F$ includes the gradient of the mean nonlinear correction $\langle u'\cdot\nabla u'\rangle$ and any fluctuating body-force gradient. For solenoidal forcing and periodic homogeneous directions the pressure Poisson equation gives

$$
-\Delta p'=Q-\langle Q\rangle+2G A_{21}.
$$

Thus the channel $D$ includes the uncentred quadratic source alone. Using total pressure fluctuations to infer it without removing the rapid term would bias the result. Contracting the gradient equation with $4QA$ under the trace gives $D_t Q^2$. The direct linear mean-gradient contribution is

$$
-8G Q(A^2)_{21}.
$$

The curvature term contributes $-4G' u'_2 Q A_{21}$. The full averaged budget also contains pressure, transport, nonlinear, forcing and viscous terms. A normalized budget must track $I_1$ as well. None of the four scalars identifies the direct shear correlation. For example, conjugating $A$ by the proper rotation $\mathrm{diag}(-1,1,-1)$ at fixed laboratory mean gradient preserves every scalar and reverses $Q(A^2)_{21}$. This is a one-point identifiability argument, not a construction of a second stationary channel solution. We therefore sampled full gradient matrices and measured the shear contribution separately.

## Uncertainty and scope

Perturbing each ordinate by ±0.10 PDF point with fixed axes and allowing ±0.0005 for Table 5 rounding changes channel $R_4$ by at most 0.0073 per point and channel Reynolds numbers by 0.185. The ordering and the turnover survive this test. At HIT 140 the corresponding $R_4$ range is 7.078–7.126. These are sensitivity tests only. No independent block errors, grid corrections or simultaneous confidence intervals are available from these figures. The channel analysis used ten snapshots [C]. No significance test follows from the number of spatial points.

[P] [Pumir (2017)](https://arxiv.org/abs/1707.00157), concluding discussion, motivates the fourth-order comparison. [U] [Universality of extreme events in turbulent flows](https://arxiv.org/abs/2412.09801), Figs. 3–5, uses a centreline slab for its channel comparison. Its flatness matching cannot be transferred directly to the log layer. The [additional calculations](RESULTS.md) provide independent shear estimates and a second comparison using strain flatness. A stationary causal decomposition and general universality test remain open.

## Reproduction

Use Python 3.11 in this directory. Run the following commands.

    python -m pip install -r requirements.txt
    python reproduce.py
    python plot.py
    python analyze.py
    python response.py

The first script fetches [C] and [H] if absent, checks the exact PDF hashes, verifies the plotted coordinate pairing and outputs the CSV files. The tables store extra digits for reproducibility. Compare stdout with results.txt. A changed PDF layout requires rechecking vector indices. The second script draws the comparison. The final two scripts use the archived moment files. See METHODS.md for regeneration from flow samples. No raw DNS fields are bundled. The submission search is documented in log.md.

AI assistance included literature search, derivation, coding and drafting with OpenAI Codex. Writing workflow reference: Kassis et al., [Scientific Agent Skills](https://arxiv.org/abs/2609.00065) (2026). Human verification and publication approval remain pending.

