# Sampling and dynamical checks

These calculations test whether changes in the numerator and denominator of each ratio respond in the same way to a mean shear. They estimate instantaneous terms in the Navier–Stokes balance. A finite change of a stationary distribution after altering the forcing or the shear would require additional information.

## Definition of the response

Let $L$ be a contribution to the material derivative of the gradient $A$, let $T=\operatorname{sym}L$, and let $v$ be the axial vector of $L-L^T$ in the convention $v_1=L_{32}-L_{23}$ and cyclic permutations. The chain rule gives

$$
X_L=2S:T,\quad Z_L=2\omega\cdot v,\quad
Y_L=2(S\omega)\cdot(T\omega+Sv).
$$

The four moment tendencies $J_i$ are the averages of $2XX_L$, $ZX_L+XZ_L$, $Y_L$ and $2ZZ_L$. At a fixed plane these represent local source terms. Wall-normal transport belongs separately in the averaged equation. With $M=Ge_1 e_2^T$ the direct contribution is $L_b=-MA-AM$. In a shearing periodic box the rapid pressure, defined by $\Delta p_R=-2G\partial_1 u'_2$, adds a Fourier multiplier

$$
\widehat L_{R,ij}=2G i k_i k_j k_1 \widehat u'_2/|k|^2 .
$$

The trace of the sum vanishes. The pressure part is symmetric, so it makes no contribution to $Z_L$. It can still reverse the sign for the enstrophy **ratio** through its denominator. In the channel the pressure boundary condition and curvature matter. The periodic multiplier is used only in the homogeneous calculation.

Define the dimensionless logarithmic contribution per unit mean strain

$$
b_i=J_i/(GI_i),\quad c_i=b_i-b_1.
$$

Then the contribution to $D_t\log R_i$ is $Gc_i$ in the homogeneous averaged budget. For $g=R_3/R_2$ it is $G(c_3-c_2)$ and for $V=R_4-R_2^2$ the corresponding fractional rate is $G(R_4c_4-2R_2^2c_2)/V$. We evaluate $L_b$ alone and, in the box, $L_b+L_R$. The latter equals the instantaneous difference in tendencies on switching the mean shear on versus off at the same fluctuation field, keeping all other forcing identical. It excludes the nonlinear and viscous terms shared by both evaluations. Their long-time response is unknown.

There is a symmetry check on this interpretation. At fixed fluctuation statistics each of these two source terms is linear in the imposed shear. Rotating a homogeneous isotropic ensemble by 180 degrees about axis 2 preserves the ensemble and reverses the sign of $M$. The scalar average must be zero. A nonzero measured susceptibility therefore quantifies the coupling to anisotropy. This argument also works for the direct local term for an isotropic one-point gradient distribution.

## Homogeneous shear calculation

We solve for the solenoidal fluctuations about $(Gy,0,0)$ on a cube of side $2\pi$ periodic in $(x-Gty,y,z)$. A stationary energy scale is encouraged through low-mode feedback $f=\alpha P_{0<|k|^2\le4.01}u'$ where $\alpha=0.18+1.2(0.96-E)$, $E=\langle |u'|^2\rangle/2$. This can remove energy during strong production. The coefficient is refreshed every five steps. The unit shear supplies the main input over the measured windows. These are controlled homogeneous shear runs, with a finite cubic box and a particular large-scale control. The forcing, box and sample size differ from the homogeneous shear simulation in [C].

For residual strain $s\in[-1/2,1/2)$ the physical wavevector is $k=(n,j-sn,l)$. At a unit remap $j$ becomes $j-n$. For $N=144,192$ keep $|k_i|<N/3$ in all directions. Use the Fourier transform $B$ of $u'\times\omega$. Differentiating $k\cdot\widehat u'=0$ gives

$$
\partial_t\widehat u'=B-G\widehat u'_2 e_1
-\frac{k}{|k|^2}(k\cdot B-2Gk_1\widehat u'_2)
+(\alpha\mathbf1_{|k|^2\le4.01}-\nu |k|^2)\widehat u'.
$$

The zero mode is suppressed. Advancing the unprojected Runge–Kutta stage value while projecting the field used for its right-hand side preserves third-order accuracy on a smooth Kelvin mode. Stage abscissae are 0, 1 and 1/2. Modes leaving the retained range are discarded, so the analytic test does not assert third-order convergence of a turbulent statistic. Single-precision GPU fields are reduced with double-precision means. Products for the right-hand side use the native grid. The fourth-order moments use $4N/3$ nodes per sheared coordinate. To see why this suffices, the four streamwise wave numbers sum to a multiple of $4N/3$ only if they sum to zero. Then the four physical wall-normal wave numbers sum to the sum of their integer labels, again strictly below $4N/3$ in absolute value. The same bound applies directly to the spanwise sum.

Initial velocity modes come from the real FFT of Gaussian white noise on a 48-cube, filtered by $\exp(-|k|^2/10)$, projected and scaled to mean component variance 0.64. A fixed seed gives common initial modes. The three runs are not independent realizations. The two main grids use $\nu=0.0055$ and $\Delta t=1/160$. At $\nu=0.00425$, the same time step produced an energy blow-up after $t=21$. The aborted trajectory is retained as low192.csv with its log. We exclude it entirely. The replacement starts at zero with $\Delta t=1/240$. Its feedback refresh time also changes.

Each completed trajectory runs to 32 time units. We average moments before forming ratios, on 96 snapshots at spacing 0.25 in $[8,32)$. Six four-unit blocks give a descriptive standard deviation divided by $\sqrt{6}$. Temporal dependence, intermittent bursts, finite-box bias and imperfect equilibration can all survive this estimate. analysis.txt reports the block values. The energy check compares the trapezoidal integral of production plus external input minus dissipation to the measured change in energy, divided by integrated dissipation. The nominal resolution diagnostic is $(N/3)(\nu^3/\langle\epsilon\rangle)^{1/4}$. Neither check proves convergence of intermittent moments.

## Independent channel sampling

Data were obtained from the [Johns Hopkins Turbulence Databases](https://turbulence.pha.jhu.edu/Channel_Flow.aspx), using their public [web form](https://turbulence.pha.jhu.edu/webquery/query.aspx) under the [JHTDB attribution terms](https://turbulence.pha.jhu.edu/citing.aspx). See Graham et al., Journal of Turbulence 17 (2016), 181–215, [database description](https://doi.org/10.1080/14685248.2015.1088656). This is new sampling of the same underlying database as [C]. It does not supply an independent channel realization.

At times $2.5+2j$, $j=0,\ldots,9$, we requested GetVelocityGradient at nominal wall coordinates 127, 191, 255, 383, 511 with FD8NoInt and no temporal interpolation. Each plane and time uses 28 by 14 stratified random base points with nine offsets per point. The 3528 observations at each plane and time are spatially dependent. Nominal locations were converted with $y=-1+y^+/1000$ and actual nearest grid indices matched to the [nodes](https://turbulence.pha.jhu.edu/docs/channel/y.txt). The [mean profiles](https://turbulence.pha.jhu.edu/docs/channel/profiles.txt) supply $\langle (u'_1)^2\rangle$, $G$ from the viscous stress fraction, and the conversion $u_\tau=\nu y^+/(1+y)$ with $\nu=5\times10^{-5}$. The Taylor number estimated here combines this velocity variance with the sampled longitudinal derivative variance.

Subtract the ensemble shear $G$ from the 12 component of the measured gradient. The default subtracts a third of the remaining trace from each diagonal to correct a finite-difference divergence error. Variants 1 and 2 respectively omit the trace correction or estimate the mean shear from the samples. The relative rms divergence before correction is in analysis.txt. Uncertainty summaries use ten time groups, never individual points, with the same caveat about temporal dependence. Because of fourth-moment noise the denser published profile remains the primary ratio estimate. Our direct-shear estimates use the new samples.

## Reproduction

From this directory, first run the commands in README.md. With the archived moment files, the remaining calculations use only NumPy.

    python analyze.py

For a fresh channel retrieval run the following commands once. The public service may change or be temporarily unavailable. The source hash list removes carriage returns before hashing to accommodate line endings.

    python download.py
    python sample.py
    python channel_stats.py

The full GPU calculation uses Python 3.11, NumPy 1.26.4 and CuPy 13.6.0 for CUDA 12 with the CUDA runtime, cuFFT and NVRTC available. The local GPU was an RTX 4060 Laptop. Re-run in a copy without the three output CSV files, as the solver refuses to overwrite them.

    python verify_dns.py
    python shear_dns.py --N 144 --G 1 --nu .0055 --dt .00625 --steps 5120 --every 40 --seed 43 --out hst144
    python shear_dns.py --N 192 --G 1 --nu .0055 --dt .00625 --steps 5120 --every 40 --seed 43 --out hst192
    python shear_dns.py --N 192 --G 1 --nu .00425 --dt .004166666666666667 --steps 7680 --every 60 --seed 43 --out fine192
    python analyze.py

The implementation test compares two padding factors, checks strain remapping and the energy rate, compares the analytic shear switch against a centred difference, and integrates a Kelvin wave through a remap. For initial mode $(1,0,0)$ polarized along axis 2, the exact velocity amplitude at unit time is $(1/2,1/2,0)\exp(-4\nu/3)$. Relative errors for 4, 8 and 16 steps were 0.001740, 0.000222 and 0.0000279. See validation.txt. The older pilot code in baseline.py is used only for the independent padding calculation. GPU libraries and chaotic divergence can affect numerical replay. Compare statistics and validation diagnostics across hardware.
