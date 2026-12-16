# Can a spacecraft test proton transport across velocity-space curves?

The [identifiability results](proton-heating-identifiability.md) assume a known kinetic residual $R$. A spacecraft samples a distribution. Under the local steady radial model, [two profiles at each distance](#two-profiles-for-the-integrated-tests) suffice to evaluate the integrated tests without fitting a two-dimensional diffusion tensor. The [E10 and E11 feasibility audit](../reports/heating/01-psp-sign-feasibility.md) checks the available samples and orbit geometry. It does not infer a flux.

## 1. A single trajectory leaves a physical ambiguity

Take $u=v_\parallel$, $y=v_\perp^2/2$ and $p=2\pi f$ in a common frame. Locally consider radial transport at speed $U+u$ with the field aligned outward. Let the spacecraft radius be $r_s(t)$. Two distributions can differ by

$$
\delta p(r,t,u,y)=[r-r_s(t)]\,b(u,y).
$$

They agree at every spacecraft sample, including every derivative taken along that trajectory. At the spacecraft, however,

$$
[\partial_t+(U+u)\partial_r]\delta p
=[U+u-\dot r_s(t)]\,b(u,y).
$$

Choose $b$ supported where $p>0$, small in a finite neighbourhood, with $\int b\,dy=0$ at each $u$ but $\int yb\,dy\ne0$ on part of the domain. This preserves density and the entire parallel marginal while allowing different perpendicular power. Additional terms acting only on velocity at the spacecraft cannot distinguish these two distributions. One can impose stationarity, constrain the spatial gradient independently or bound the missing terms. Increasing the cadence on the same path alone leaves this freedom.

### Even the sign can be ambiguous

The previous example preserves the parallel marginal, so it does not by itself establish ambiguity of the [crossing rate $\mathcal J_a$](proton-heating-model-comparison.md#3-from-a-local-prediction-to-a-quantity-constrained-by-conservation). For that question write $z$ for outward parallel velocity, $c=U+z-\dot r_s$ and $\Phi' = a$, where $a$ is smooth, nonnegative, compactly supported and integrates to one. Let $\Phi$ vanish to the right of the band. Take smooth, compactly supported functions $g(z)$ and $h(y)$ with $\int h\,dy=1$. Add

$$
\delta p=\epsilon (r-r_s(t))\,\eta(r-r_s(t))\,g^{(4)}(z)h(y)
$$

with a smooth cutoff $\eta=1$ near zero. Work within an open region of positive $p$ and fixed velocity coordinates. The perturbation vanishes everywhere on the trajectory. At every nearby radius it preserves all moments with parallel powers through three, since $\int z^k g^{(4)}dz=0$ for $k=0,1,2,3$. Thus even extra information about density, bulk velocity and temperature can be identical.

On the trajectory the change in the residual and one associated compactly supported flux are

$$
\delta R=\epsilon c\,g^{(4)}h,\qquad
\delta F_z=-\epsilon(cg'''-g'')h,\qquad \delta G=0 .
$$

Differentiating gives $-\partial_z\delta F_z=\delta R$. Its integrated number, momentum and energy moments vanish, yet four integrations by parts give

$$
\delta\mathcal J_a
=\epsilon\int\Phi\,c\,g^{(4)}\,dz
=\epsilon\int(c\,a'''+4a'')g\,dz .
$$

The factor multiplying $g$ cannot vanish everywhere. Otherwise $c\Phi$ would be a single cubic or lower polynomial, zero on the right and equal to $-c$ on the left. When $p$ is positive near a nonzero part of that factor, choose a bump $g$ there. Either sign of $\epsilon$ is possible. In the absence of gradient bounds one may shrink the radial support to keep $p+\delta p$ positive for any finite amplitude. The same observations can therefore give positive, zero or negative crossing rates under conservation alone. This construction allows general fluxes. It does not show that each of the three specific diffusion laws can realize a given dataset.

For a dimensionless example put $x=z+1$ on $-1\le z\le0$, $c=1+x$, $a=2772x^5(1-x)^5$ and $g=x^7(1-x)^7$. Extend $a$ and $g$ by zero. The change in crossing rate is exactly $-294\epsilon/96577$. Starting from zero residual, reversing $\epsilon$ reverses the inferred sign while retaining all measurements on the path.

### How accurate must a steady approximation be?

Take a local one-dimensional transport operator $R=\partial_t p+v_r\partial_r p+\mathcal K p$, where $\mathcal K$ contains known terms evaluated at the spacecraft, and $D_s p=\partial_t p+\dot r_s\partial_r p$. Substitution for $\partial_r p$ gives, for $\dot r_s\ne0$,

$$
R_{\rm steady}=\frac{v_r}{\dot r_s}D_s p+\mathcal K p,
\qquad R-R_{\rm steady}=-\frac{v_r-\dot r_s}{\dot r_s}\,\partial_t p .
$$

If $|\partial_t p|\le T$ in this frame, the missing temporal contribution is bounded by

$$
B_t=\int |\Phi|\,\frac{|v_r-\dot r_s|}{|\dot r_s|}\,T\,dz\,dy .
$$

For a radial average include the same nonnegative radial weight throughout. A sufficient condition for a strict sign is $|\widehat{\mathcal J}_{a,\rm steady}|>B_t+B_{\rm other}$, where $B_{\rm other}$ bounds the remaining errors including all boundary, response, frame and transverse terms. The bound needs the full support of $\Phi$. A large multiplier within the band diagnoses sensitivity. The product can still be small for a stable plasma, and terms of opposite signs can cancel. At a radial turning point the substitution fails. Along a nonradial path transverse sampling must also be modelled or bounded. The measured time derivative on the path cannot independently bound $\partial_t p$.

The [two-point calculation](proton-heating-two-point-bound.md) asks a narrower question. Under specified force, tube and stationarity assumptions, two distributions can sometimes bound the cumulative current from above without estimating a local radial derivative. The bound need not determine its sign.

## 2. Test an integral under an explicit transport model

For illustration, take the local steady, radial guiding-centre equation used in [Ervin et al. (2026), Eq. 1](https://arxiv.org/html/2607.11880v1), also discussed in the [inversion note](proton-heating-inversion.md#1-from-spacecraft-samples-to-a-kinetic-residual). Use outward positive $u$ in this section. Convert both velocities and wave directions when the magnetic field points inward. Put $L=d\ln A_{\rm tube}/dr$ and $a=U(r)+u$. In the new coordinates the assumed residual is

$$
R=a\,p_r+L y(p_u-a p_y)=\mathbf b\cdot\nabla p,
\qquad\mathbf b=(a,Ly,-Lya)
$$

with derivatives in $(r,u,y)$. A time-dependent stream, acceleration of the reference frame, changes in field direction and omitted forces require separate modelling or uncertainty bounds. Check that radial motion samples a sufficiently stable source. Avoid treating a change of stream or a turn at perihelion as a spatial derivative.

For a smooth window $\psi(r,u,y)$ integration by parts gives

$$
T_\psi=\int_D\psi R\,dr\,du\,dy
=\int_{\partial D}\psi p\,\mathbf b\cdot\mathbf n\,d\Sigma
+\int_D K_\psi p\,dr\,du\,dy ,
$$

$$
K_\psi=-a\psi_r-Ly\psi_u+Lya\psi_y-(U'-La)\psi .
$$

The term $U'-La$ comes from the divergence of $\mathbf b$ in these coordinates. This identity shifts derivatives onto the chosen window and known coefficients. It does not remove transport uncertainty. Taper at radial endpoints and keep the surface term at every exposed cut where it does not vanish.

Consider two choices of window with a smooth radial weight $\zeta(r)$ and velocity weight $\chi$.

- Use $\psi=\zeta(r)\chi(u)$ for purely perpendicular transport.
- Use $\psi=\zeta(r)\chi(C_V(r,u,y))$ for transport along a specified family of scattering curves.

Each candidate predicts $T_\psi=0$ for its own windows if all relevant curves are covered and there is no unaccounted endpoint flux. Include the radial derivative of $C_V$ when the wave branch changes with distance. Define the wave family independently of the tested residual. Moving cuts or a changing normalization can otherwise mimic a signal.

### Two profiles for the integrated tests

At each radius retain two profiles. The number density per unit $u$ is $P_0$ and the perpendicular energy density per unit $u$ is $m_pP_1$, with

$$
P_0(r,u)=\int_0^\infty p\,dy,\qquad
P_1(r,u)=\int_0^\infty y p\,dy .
$$

With complete perpendicular coverage and vanishing endpoint terms, integrating the transport equation gives

$$
\int R\,dy = a(\partial_r P_0+L P_0)+L\partial_u P_1,\qquad
\frac{Q_\perp}{m_p}=\int a(\partial_r P_1+2L P_1)\,du .
$$

The second identity also requires vanishing parallel end terms when integrating over all $u$, including the term involving $\int y^2p\,dy$. The factor two comes from integrating $-y^2\partial_y p$ by parts. The factor $a$ multiplies the radial derivatives. Moving it inside a derivative would introduce an extra term when $U$ varies.

There is a way to use these profiles without differentiating noisy data. For $\psi=\alpha(r,u)+y\beta(r)$ the weight above is exactly $K_\psi=k_0+y k_1$, where

$$
k_0=-a\partial_r\alpha-(U'-La)\alpha,\qquad
k_1=-a\beta'-L\partial_u\alpha+(2La-U')\beta .
$$

If the surface term vanishes, $T_\psi=\int (k_0P_0+k_1P_1)\,dr\,du$. A smooth, normalized $\zeta(r)$ that vanishes at the radial endpoints yields the following choices.

| Target averaged over the selected radial interval | $\alpha$ | $\beta$ |
| --- | --- | --- |
| Change in a weighted parallel population | $\zeta\chi(u)$ | $0$ |
| $Q_\perp/m_p$ | $0$ | $\zeta$ |
| $M[V]/m_p$ for either wave family | $\zeta\int_{u_*}^u[x-V(r,x)]\,dx$ | $\zeta$ |

This reduction applies to the [integrated comparisons](proton-heating-identifiability.md#5-comparing-the-three-limiting-cases). A nonlinear window selecting a thin curved band generally needs the distribution within that band. Keeping only the overall density and perpendicular temperature would also lose the dependence on $u$. A density constraint cannot guarantee a reliable $P_1$ in the tails.

## 3. When a partially observed distribution suffices

For two levels $s_1<s_2$ of a label $L_v(u,y)$, the closed-domain identity is

$$
\Gamma_{L_v}(s_2)-\Gamma_{L_v}(s_1)
=-\int_{s_1<L_v<s_2} R\,du\,dy .
$$

The difference uses only the band between the levels. A hole inside the smaller contour need not matter if the entire band and the support of the measurement weights are covered. The two absolute crossing rates still have an unknown common offset if only the band is observed. If a gap cuts the band, its edges carry an unknown flux. Multiplying by an arbitrary mask introduces a gradient along the proposed scattering path and can spoil the zero prediction.

For a velocity window $W$ on a fixed region $D_v$ the exact identity is

$$
\int_{D_v} W R\,du\,dy=
\int_{D_v} (F\,\partial_u W+G\,\partial_y W)\,du\,dy
-\int_{\partial D_v} W\,\mathbf j\cdot\mathbf n\,d\ell .
$$

For tangent motion take $W=\chi(C_V)$. The interior term vanishes. When a curve meets an unmeasured cut, the remaining term needs a bound or a boundary measurement. An observed half of a shell is insufficient unless flux through its cut is constrained.

## 4. Check the response before interpreting a signal

Suppose $z$ contains nonnegative integrated populations on a declared grid, $q$ contains the corresponding target weights (including quadrature), and $t_0$ is a known boundary contribution. Write the noiseless measurement mean and target as

$$
\bar m=M z+N\eta,\qquad T_\psi=q^T z+t_0 .
$$

$M$ includes time integration, instrument response and field-aligned coordinates. $N\eta$ represents unknown additive nuisance terms. For unrestricted local perturbations around an interior solution the target is identifiable in this finite representation exactly when a vector $\lambda$ satisfies

$$
M^T\lambda=q,\qquad N^T\lambda=0 .
$$

Then $T_\psi=\lambda^T\bar m+t_0$. Otherwise a perturbation in the joint null space changes the target with no change in the mean data. Nonnegativity, population bounds or a fitted distribution can further restrict the range. Record these assumptions explicitly. A coarse grid can create apparent identifiability by merging observed and unobserved populations.

**A simple bound.** Take $N^T\lambda=0$. Suppose $e=q-M^T\lambda$ is supported on missing cells and their total population is bounded by $n_{\rm miss}^{\max}$. If $|\lambda^T(m-\bar m)|\leq B_{\rm noise}$, then

$$
|T_\psi-(\lambda^Tm+t_0)|
\leq B_{\rm noise}+\lVert e\rVert_\infty n_{\rm miss}^{\max}.
$$

For multiple exposures, sum the separate error bounds with the appropriate weights. If the residual also covers measured cells, include those populations in the bound. A cap on density alone cannot bound a moment with unbounded velocity weights or an arbitrary velocity-space edge flux. Treat these cases as unresolved without further information. Recompute across plausible transport, response, sign, wave and boundary models. Correlated errors enter jointly. A poorly conditioned estimator can be useless even when the row-space equations have an exact solution.

## 5. What needs to be checked for Parker Solar Probe?

The [SWEAP SPAN-I release notes, pp. 3–5](https://sweap.cfa.harvard.edu/spi_data_release_notes.pdf) describe a partially obstructed distribution, scan ordering and a version-dependent coordinate correction. [Klein et al. (2026)](https://doi.org/10.1007/s11207-026-02756-5) illustrate an angular field-of-view metric. A high fraction of the distribution in view can coexist with a gap exactly where a curve is tested.

- Reconstruct the exposure and angular response for each scan before averaging. Separate an exposed zero count, a missing measurement and a blocked direction. Under gyrotropy, partial gyrophase sampling may constrain an $(u,y)$ bin if its response is known. Check this assumption with independent sectors when possible.
- The [G7 D5 routine](../scripts/topology/03_run_d5_phase_space_tda_array.py#L755) checks peak position and edge flux, groups selected scans and replaces nonpositive or nonfinite fluxes and counts with zero. Its absolute field dot product allows an axis reversal. Preserve signed directions, individual quality flags and timestamps for this test. A threshold on observed counts can preferentially remove depleted cells.
- D5 uses a median of scaled SPAN-I densities. [The calibration](../scripts/catalog/02_calibrate_and_pfss_array.py#L418) estimates one scale per encounter or uses a fallback. An independent density bound would require matched exposures and a defensible conversion from electron to proton density. [The stored one-minute fields](../scripts/catalog/02_calibrate_and_pfss_array.py#L466) permit a future check of timing, source tier and composition. A bound $n_{\rm miss}^{\max}=n_{\rm total}^{\max}-n_{\rm seen}^{\min}$ needs both limits on the same population. A negative difference signals inconsistency.
- As a control, keep a distribution fixed while varying the orientation and angular mask. Remove a sector in one scan and retain a genuinely observed zero elsewhere. A procedure that reports adequate coverage in an unobserved region or unexplained transfer under the control needs revision.

**Interpretation.** A candidate is disfavoured only if the admissible range of its predicted-zero statistic excludes zero after accounting for coverage, sampling and nuisance terms. A range spanning zero can mean agreement or insufficient precision. Report the range, the assumptions and which alternative predictions it can separate. No numerical rejection threshold, sample selection or mechanism verdict is implied here.

## Algebra checks

For the crossing-rate counterexample, use normalized $a\propto x^l(1-x)^m$, $g=x^n(1-x)^o$ and $c=x+d$ on the unit interval. For $l,m=4,5,6$, $n,o=5,6,7$ and $d=-3,-1,0,1,7$, exact polynomial integration gave the same answer from $\Phi\,\delta R$, $a\,\delta F_z$ and the fourfold integration by parts in all 405 cases. The low-order moment changes vanished.

The following checks used exact polynomial arithmetic on the unit cube in $(r,u,y)$ with $U=2+r^2$ and $L=1+r$. They check the formulas independently of spacecraft data.

- For $p$ and $\psi$ chosen independently from $r^i u^j y^k$ with each exponent in $\{0,1,2\}$, direct integration of $\psi R$ agreed with the expression using $K_\psi$ and all six boundary faces for all 729 pairs.
- Multiply each of the 27 test populations by $u(1-u)(1-y)$. Use $\zeta=6r(1-r)$ and take $\psi$ equal to $\zeta u^2$, $\zeta y$ or $\zeta[y+u^2/2-(1+r)u]$. The full integral and the two-profile formula agreed in all 81 cases. The last window depends on a changing phase speed.
