# Can the proton measurements determine a two-dimensional heating map?

[ADR-0004](adr/0004-distinguish-cyclotron-resonant-and-stochastic-heating.md) selects the signed perpendicular power density $H_\perp(u,w)$ as the primary target. Here $u=v_\parallel$ is signed along the local mean magnetic field and $w=v_\perp\geq0$. We use the [particle flux convention](proton-heating-in-velocity-space.md) throughout. The arguments below are analytical. No event or inference method has been selected.

The [identifiability analysis](proton-heating-identifiability.md) builds on sections 2–5 to classify recoverable integrals, test ideal scattering directions and account for incomplete observations.

**What the data can tell us.** A velocity bin can gain protons through any of its faces. A change in its population constrains the net inflow. To measure perpendicular work we need to know how particles move across the faces of constant $w$. Even perfect population changes leave a freedom to circulate particles around adjacent bins. Additional physics or independent measurements can restrict that freedom.

| Information available | What it constrains |
| --- | --- |
| A single measured distribution | Particle and energy content within the measured range |
| A kinetic residual $S$ with transport accounted for | Net particle inflow in each velocity bin |
| $S$ over the full parallel range with the boundary conditions in section 3 | The projected profile $h_\perp(w)$ |
| $S$ and independent constraints on the velocity-space flux | The parts of $H_\perp(u,w)$ that satisfy a recoverability test, such as the one in section 4 |

## 1. From spacecraft samples to a kinetic residual

Let $f(u,w)$ be the gyrotropic phase-space density, with $n_p=2\pi\int du\int_0^\infty w f\,dw$. A single distribution gives no rate by itself. At fixed inertial velocity coordinates a spacecraft samples

$$
\frac{d f_{\rm sc}}{dt}=\partial_t f+\dot{\mathbf x}_{\rm sc}\cdot\nabla_{\mathbf x} f.
$$

Consecutive scans may sample different plasma. Recentring, rotating the field axis or rescaling by a changing thermal speed also moves bin boundaries. Use a common physical velocity frame or explicitly include these terms. Separate spatial transport, expansion, forces and any independently estimated sources before interpreting a residual $S$ as the contribution of the processes of interest. Unmodelled terms enter the same residual.

For example, [Ervin et al. (2026)](https://doi.org/10.1103/s4q4-v7rm) studied a two-hour interval in Parker Solar Probe encounter 8 with approximately stable source connectivity and nearly radial sampling. In their [local steady model, Eq. 1](https://arxiv.org/html/2607.11880v1), with the parallel coordinate $u_r$ taken positive outward, the required diffusion term is

$$
S=(U+u_r)\partial_r f+
\frac{w}{2}\frac{d\ln A}{dr}
\left[w\partial_{u_r} f-(U+u_r)\partial_w f\right].
$$

Here $U$ is the radial flow speed and $A$ is the flux-tube area. This approximation neglects large-scale radial forces. An inward radial field gives $u_r=-u$ for a common velocity origin. For oblique fields check the geometry before using the equation. Spacecraft time order can run opposite to the outward flow. Dividing a time difference by a small radial displacement can amplify temporal variability or a change of source.

The authors used multiple distributions, a discretized symmetric diffusion tensor and a singular value decomposition. Their two-dimensional $D_{ww}$ and reduced heating profile provide a benchmark. Computing our $H_\perp$ also requires the flux, including any mixed term $-D_{wu}\partial_u f$. Check the normalization and the order of integration and multiplication before comparing projected profiles.

## 2. What is missing even with exact S?

With velocity-space particle flux $\mathbf J=(J_u,J_w)$,

$$
S=-\partial_u J_u-\frac{1}{w}\partial_w(wJ_w),
\qquad H_\perp=2\pi m_p w^2 J_w .
$$

If $wJ_w$ vanishes at the axis and $J_u$ is independently known, direct integration gives

$$
H_\perp(u,w)=-2\pi m_p w\int_0^w s\left[S(u,s)+\partial_u J_u(u,s)\right]ds .
$$

Setting $J_u=0$ would answer this equation by assumption. It would exclude parallel transport in velocity space, including the parallel part of resonant pitch-angle scattering.

**An exact ambiguity.** Choose any smooth $\psi(u,w)$ with support strictly inside the velocity domain, away from $w=0$. Add

$$
\delta J_u=\frac{1}{w}\partial_w\psi,\qquad
\delta J_w=-\frac{1}{w}\partial_u\psi .
$$

Since $w\delta S=-\partial_u\partial_w\psi+\partial_w\partial_u\psi=0$, the population changes and all boundary fluxes are unchanged. Yet

$$
\delta H_\perp=-2\pi m_p w\,\partial_u\psi .
$$

This can shift apparent power into or out of a predicted resonance band. For a velocity band $a<u<b$ the change at fixed $w$ is $-2\pi m_p w[\psi(b,w)-\psi(a,w)]$. It vanishes for the full parallel range. More precise measurements of the same divergence cannot remove this ambiguity.

**A constraint to test.** Even a smooth symmetric positive definite diffusion tensor can admit this ambiguity for a single $f$ if its entries vary freely with velocity. Suppose $\mathbf J=-Dg$, $g=\nabla_{(u,w)}f$, and choose the support where $|g|$ and the smallest eigenvalue of $D$ are bounded away from zero. With $a=-\delta\mathbf J$ and $G=g^Tg$, take

$$
\delta D=\frac{a g^T+g a^T}{G}-\frac{(a^Tg)gg^T}{G^2}.
$$

Then $\delta D$ is symmetric and $\delta D\,g=a$. Scaling $\psi$ sufficiently small preserves positive definiteness. This argument allows a different tensor for each distribution. Sharing a tensor across independently varying distributions, prescribing a physical scattering direction or measuring another flux component adds information. Each such restriction needs a check on its validity and on the conditioning of the resulting inverse problem.

## 3. What survives integration?

For finite parallel limits $a,b$ define $F(w)=\int_a^b J_w(u,w)\,du$. Integrating the continuity equation for a rectangular region gives

$$
w F(w)=w_0 F(w_0)-\int_{w_0}^{w}s
\left[\int_a^b S(u,s)\,du+J_u(b,s)-J_u(a,s)\right]ds .
$$

For the complete parallel range with vanishing parallel end fluxes, a regular axis and known $S$, the secondary profile is

$$
h_\perp(w)=-2\pi m_p w\int_0^w s\,ds\int_{-\infty}^{\infty} S(u,s)\,du .
$$

A missing core, unobserved wings or a changing field of view can leave unknown edge terms. Masked bins cannot simply be set to zero. With full coverage and vanishing energy fluxes at the boundaries, $Q_\perp=\int h_\perp\,dw=\pi m_p\int w^3 S\,du\,dw$. For a number-conserving process also check $\int 2\pi w S\,du\,dw=0$. These are integral consistency checks. They cannot validate the location of a two-dimensional peak.

**A test near resonance.** Choose a smooth window $b(u)$ from independent wave information. With the same energy boundary assumptions,

$$
\pi m_p\int b(u)w^3 S\,du\,dw
=\int b(u)H_\perp\,du\,dw
+\pi m_p\int b'(u)w^3 J_u\,du\,dw .
$$

The left side measures how the residual changes the perpendicular energy content of the selected population. Parallel transport across its edges contributes even if $J_w=0$. Predict both terms when testing a model against this moment. The identity reduces to the full power check for $b=1$.

## 4. Can several scans constrain the work without choosing a heating mechanism?

Consider one candidate closure. Suppose all scans $i$ in a short, physically coherent interval sample the same smooth, symmetric diffusion tensor $D(u,w)$ in the same frame. Assume drift and other terms have already been handled in $S_i$. For $w>0$, substituting $\mathbf J_i=-D\nabla f_i$ and applying the product rule gives the local linear system

$$
S_i=X_i\theta,\quad
X_i=(f_{i,uu},\,2f_{i,uw},\,f_{i,ww},\,f_{i,u},\,f_{i,w}),\quad
\theta=(D_{uu},D_{uw},D_{ww},B_u,B_w)^T ,
$$

$$
B_u=\partial_uD_{uu}+\partial_wD_{uw}+D_{uw}/w,\qquad
B_w=\partial_uD_{uw}+\partial_wD_{ww}+D_{ww}/w .
$$

Subscripts on $f_i$ denote derivatives. At a given velocity the target is the linear combination

$$
H_{\perp,i}=c_i^T\theta,\qquad
c_i^T=-2\pi m_p w^2(0,\,f_{i,u},\,f_{i,w},\,0,\,0).
$$

Stack the rows $X_i$ into $X$ and residuals into $\mathbf S$. For a consistent local system with the five coefficients free, $H_{\perp,i}$ is unique exactly when $c_i^T$ lies in the row space of $X$. Indeed, if $X^T\lambda=c_i$ then $H_{\perp,i}=\lambda^T\mathbf S$. Otherwise a vector in the null space of $X$ changes the work while preserving all residuals. A rank of five is sufficient for every target. Some targets can be determined at lower rank. Many scans that differ only in amplitude give at most one independent row.

**Two-scan example.** At one velocity let both scans have the same gradient, with $f_{1,u}=f_{2,u}=0$ and $f_{1,w}=f_{2,w}\ne 0$. Suppose only the $ww$ curvature changes among the second derivatives. Subtraction then gives

$$
D_{ww}=\frac{S_2-S_1}{f_{2,ww}-f_{1,ww}},\qquad
H_{\perp,1}=-2\pi m_p w^2 f_{1,w}D_{ww}.
$$

Two equations then determine the work without determining the other coefficients. As the curvature difference approaches zero, even a small residual error can dominate this estimate.

This is a local diagnostic derived here. It does not specify the stencil in Ervin et al. A global fit can impose extra relations between $B_u,B_w$ and $D$. For real data, nondimensionalize the system, propagate correlated errors in $X$, $c_i$ and $\mathbf S$, and test the sensitivity of the work to poorly constrained directions. Large weights $\lambda$ can amplify very small errors. Check that the tensor can plausibly remain common as the distribution changes. A longer window may improve apparent rank while violating that assumption.

## 5. A check along the parallel velocity axis

There is a useful constraint even before fitting a tensor. Define the change in the parallel marginal and the integrated parallel particle flux by

$$
N_S(u)=2\pi\int_0^\infty wS(u,w)\,dw,\qquad
A_u(u)=2\pi\int_0^\infty wJ_u(u,w)\,dw .
$$

The continuity equation gives $N_S=-\partial_u A_u-2\pi[wJ_w]_0^\infty$. If the edge term and $A_u(-\infty)$ vanish,

$$
A_u(u)=-\int_{-\infty}^u N_S(x)\,dx .
$$

Pure perpendicular diffusion with $J_u=0$ conserves the number of protons at each $u$ and predicts $N_S(u)=0$. A resolved violation rules out this restricted model given the transport and boundary assumptions. A zero result still allows parallel fluxes that cancel on integration over $w$.

**Finite coverage.** For fixed observed limits $w_0,w_1$, the integral of $2\pi wS$ over $a<u<b$ and $w_0<w<w_1$ is

$$
A_u^{\rm obs}(a)-A_u^{\rm obs}(b)
-2\pi\int_a^b [wJ_w]_{w_0}^{w_1}\,du ,
$$

where $A_u^{\rm obs}$ integrates only over the observed perpendicular range. Even a purely perpendicular process can change this count. Bound the edge term and the uncertainty in $S$ before interpreting a nonzero result. Check the two sides of the resonance separately since an integral over the whole band can cancel.

**A conditional resonant profile.** Suppose the only process carrying net $A_u$ is resonant diffusion along a single family of parallel ion cyclotron wave scattering paths. Let $V(u)=\omega/k_\parallel$ be the signed phase speed of the wave resonant at $u$, constrained independently of $S$. Local energy conservation in the resonant wave frame gives the tangent condition $wJ_{w,\rm IC}=[V(u)-u]J_{u,\rm IC}$, following the [resonant surfaces in Isenberg et al. (2013)](https://doi.org/10.1088/0004-637X/773/2/164). It follows that

$$
P_{\perp,\rm IC}(u)
\equiv\int_0^\infty H_{\perp,\rm IC}(u,w)\,dw
=m_p[V(u)-u]A_u(u).
$$

This diagnostic keeps the sign of $u$ and integrates over $w$, the opposite projection to the literature profile $h_\perp(w)$. It tests whether the inferred parallel transport occurs where independently measured waves can resonate. For the [kinematic example](proton-heating-in-velocity-space.md), $u=-0.5v_A$ and $V=0.75v_A$, so a positive $A_u$ there gives positive perpendicular work under these assumptions.

**How this could fail.** Another source of parallel flux $A_{u,\rm other}$ biases this estimate by $m_p[V(u)-u]A_{u,\rm other}$. Several phase speeds at the same $u$, broad resonances, a moving velocity origin or missing perpendicular tails can also invalidate it. Test particle conservation, edge terms, field polarity and the sensitivity to the assumed wave branch. Where no resonant wave is supported, the restricted model predicts zero net parallel flux. Any unexplained power must remain unassigned unless the other channels are constrained.

**Consistency check.** Define $C(u,w)=w^2/2+\int^u[x-V(x)]\,dx$ over a domain with a specified wave branch. Its gradient is perpendicular to the ideal resonant flux. Integrating by parts with vanishing boundary terms gives

$$
2\pi m_p\int w C S\,du\,dw
=Q_\perp-m_p\int [V(u)-u]A_u(u)\,du .
$$

This moment is zero for the ideal resonant process alone and equals $Q_\perp$ for pure perpendicular diffusion. It is an algebraic cross-check on the same observations. An intermediate value can also result from other physics or a poor transport model.

## 6. Testing a mechanism against observations

Can the [three limiting cases](proton-heating-model-comparison.md) predict distinguishable changes in the measured distribution under the same observing conditions? A forward prediction also requires amplitudes and a transport prescription.

1. Start all three models with the same distribution, transport, magnetic geometry and coverage. Obtain the resonance band and fluctuation amplitudes from wave data independently of the held-out particle measurements. Carry uncertainties in these shared inputs.
2. Each model must predict both components of $\mathbf J$. Retain $H_\perp$ and its projection, then calculate $S$ from the full divergence. Equal $S$ for the same inputs makes the two instantaneous changes indistinguishable even when the maps differ.
3. Propagate the distributions along a physically justified flow path. For a steady stream, withhold a contiguous radial segment downstream in the plasma flow. Apply the actual scan geometry, time integration, energy and angular response and mask to all three predictions. Compare with held-out counts where calibrated, or with measured fluxes and their uncertainties. Keep overlapping scans and fitted gradients out of the holdout.
4. Include transport alone as a control. Check whether a gain in predictive accuracy persists after varying source evolution, unobserved boundaries and frame alignment. If different admissible maps give equally good predictions, report the spread of the maps and which projections agree. Allow mixtures, unresolved cases and failure of all three models.

A successful test would support a model-dependent interpretation of the map. A claim of irreversible heating also requires an energy budget and an assessment of reversible changes.

## 7. What the existing analysis preserves

- The [catalog](../scripts/catalog/01_ingest_catalog_e10_e24.py) includes SPAN-I Level 2 proton distributions and magnetic fields. The [G7 D5 analysis](../scripts/topology/03_run_d5_phase_space_tda_array.py) combines scans, filters bins and calculates core-centred velocities. Its main outputs are diagnostics and topology curves. The selected examples contain normalized log densities. A rate estimate needs the original absolute distributions, scan times, viewing geometry and uncertainties.
- D5 can flip the field axis to track outward propagation. Retain the actual field vector, chosen velocity origin and sign transformation for each scan. If only the axis reverses, reverse both $u$ and $k_\parallel$ so that $\omega-k_\parallel u$ is invariant. Changing the velocity origin also changes the wave frequency in that frame.
- An independent constraint could come from the perpendicular electric work. With a full gyrophase-resolved distribution $F(u,w,\varphi,t)$ and simultaneous electric field in the same frame, one work convention gives $H_{\perp,E}=e w^2\int_0^{2\pi}\langle\mathbf E_\perp\cdot\hat{\mathbf w}(\varphi)F\rangle_t\,d\varphi$. Averaging $F$ over gyrophase before forming the product removes this directional information. [Afshari et al. (2024)](https://doi.org/10.1038/s41467-024-52125-8) used field–particle correlations with MMS in the magnetosheath. A comparison would need matched work conventions, adequate cadence and gyrophase coverage. The catalog above does not specify synchronized vector electric fields. SPAN-I EFLUX is particle energy flux. Electric work alone also leaves redistribution between parallel and perpendicular motion to be accounted for.
