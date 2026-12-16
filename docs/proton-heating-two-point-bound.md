# Can two velocity distributions exclude zero parallel transport?

There is a conditional **one-sided test** for the [first observational discriminant](adr/0004-distinguish-cyclotron-resonant-and-stochastic-heating.md#first-observational-discriminant). In a steady expanding tube, compare the signed spatial proton flux below a force-adjusted velocity cut at its two ends. If this quantity increases downstream, the cumulative residual transport across the cut must be negative. The test does not recover a local crossing rate. Its assumptions have not been established for the [PSP and Solar Orbiter pilot](../reports/heating/01-psp-sign-feasibility.md#can-solar-orbiter-supply-a-second-measurement).

## 1. What is being counted?

Use a fixed, one-dimensional magnetic flux tube with area $A(r)>0$, $A|B|$ constant and $L=A'/A$. Here $r$ measures length along the outward tube. Identify it with radial distance only in the straight radial case. Assume gyrotropy, guiding-centre motion, no transverse exchange and no unaccounted sources, sinks or velocity-space edge flux. Work in a fixed inertial frame with outward parallel speed $x$, perpendicular coordinate $y=w^2/2$ and $p=2\pi f$. In a local plasma frame $z=x-U(r,t)$. Include every velocity-origin and field-direction change if using that frame.

Let $g(r)=-\Psi'(r)$ be a prescribed acceleration independent of particle velocity, with $\Psi$ the potential per unit mass. Include gravity and the mean parallel electric force in $g$ when appropriate. The mirror acceleration is $Ly$ since $\dot y=-Lxy$ by magnetic-moment conservation. These are standard focusing terms, for example in [the steady kinetic equation in section 2.1 of this solar-wind study](https://doi.org/10.3847/1538-4357/ab2fcd). The reduction below is an algebraic consequence of the stated model.

At fixed $x$ retain the parallel marginal $P_0=\int p\,dy$, the perpendicular energy profile divided by proton mass $P_1=\int y p\,dy$ and the **residual** parallel velocity-space current $\mathcal A=\int F_x\,dy$. The explicit mean force and mirror current are outside $\mathcal A$. Integrating conservative phase-space continuity over $y$ gives

$$
\partial_t(AP_0)+\partial_r(AxP_0)
+\partial_x\left[A\left(gP_0+LP_1+\mathcal A\right)\right]=0 .
$$

$AxP_0$ counts spatial transport per unit parallel speed. $\mathcal A$ counts crossings of a velocity plane per unit volume and time. Positive $\mathcal A$ moves protons toward larger $x$.

## 2. Choose a cut that follows the prescribed force

Choose a constant energy per mass $E>\max_{[r_1,r_2]}\Psi$ and use only the positive root

$$
b(r)=\sqrt{2(E-\Psi(r))},\qquad b b'=g .
$$

The positive root avoids turning points. The weights below include *all* $x<b$, even inward particles. A particle acted upon only by $g$ stays on this cut if it starts there. In the plasma frame the tested velocity is $z=b-U$, which can be negative even for $b>0$. A fixed $z/v_A$ generally follows another curve.

Define the number per unit length and the signed spatial number flux below the cut by

$$
N_<(r,t)=A\int_{-\infty}^{b(r)} P_0\,dx,\qquad
B_<(r,t)=A\int_{-\infty}^{b(r)} xP_0\,dx .
$$

Integrate continuity to $b(r)$. The derivative of the moving upper limit contributes $-A b' b P_0(b)$, exactly cancelling $A g P_0(b)$. Hence

$$
A\mathcal A(r,b,t)=-\partial_tN_<-\partial_r B_<-ALP_1(r,b,t).
$$

For the full segment the result is

$$
\mathcal I(E)=\int_{r_1}^{r_2} A\mathcal A(r,b,t)\,dr
=B_{<,1}-B_{<,2}
-\frac{d}{dt}\int_{r_1}^{r_2} N_<\,dr
-\int_{r_1}^{r_2} ALP_1(r,b,t)\,dr .
$$

All four terms have units of particles per time. A finite band follows by averaging the whole identity over $E$ with a fixed nonnegative normalized weight $\rho(E)$ above the maximum potential. Its local weight is $a_r(x)=x\rho(x^2/2+\Psi(r))$ for $x>0$ and zero otherwise. The Jacobian $x$ makes $\int a_r\,dx=1$. Thus the result concerns a specific area-weighted radial integral of the [weighted crossing rate](proton-heating-model-comparison.md#3-from-a-local-prediction-to-a-quantity-constrained-by-conservation).

## 3. What could be rejected?

Under stationarity $d\int N_<dr/dt=0$. If $L\ge0$, then $ALP_1\ge0$. Also, integrating over all $x$ gives a constant total outward particle rate $\Gamma=A\int xP_0\,dx>0$. Write $C_i=B_{<,i}/\Gamma$. Then

$$
\boxed{\frac{\mathcal I(E)}{\Gamma}\le C_1-C_2,\qquad
C_i=\frac{\int_{-\infty}^{b_i} xP_{0,i}(x)\,dx}{\int_{-\infty}^\infty xP_{0,i}(x)\,dx}.}
$$

The ratios of **signed** fluxes can fall outside the probability range. Each instrument's constant multiplicative gain cancels in its ratio. Velocity-dependent errors, partial coverage, uncertain bulk speeds and contamination remain. If $C_2$ exceeds $C_1$ even after all uncertainties, $\mathcal I<0$. Pure perpendicular diffusion along the entire path would give $\mathcal I=0$ and fail the test. Excluding a positive-sign curved model also requires its nonnegative sign prediction everywhere on the path. A negative integral alone does not select a mechanism or locate the transport.

For a range of plausible potential rises, $b_2^2=b_1^2-2(\Psi_2-\Psi_1)$. At fixed $b_1>0$, the largest rise gives the smallest $b_2$ and the smallest $C_2$ because $dB_</db=A b P_0(b)\ge0$ on the positive branch. Use this worst case only if every path stays above its turning threshold. Propagate correlated distribution and potential uncertainties together.

With imperfect stationarity use the unnormalized identity, a common positive normalization if desired, and an upper bound on the missing storage and transverse terms. For an assumed cut that misses the true force, the right side also contains $\int A(bb'-g)P_0(b)\,dr$. A contracting part of the tube can give a positive contribution. A time-dependent cut adds an endpoint-in-velocity term $A(\partial_t b)P_0(b)$ inside the spatial integral. Two measurements from different tubes, moving boundaries or two different epochs require a mapping or explicit extra terms. A compatible travel time alone supplies none of these bounds.

## 4. Why a positive upper bound is inconclusive

Consider $0\le r\le1$, $A=e^r$, $\Psi=r$ and $E=5/2$. Use a smooth compactly supported $F(x)\ge0$ on $x>0$ that equals one throughout the cut range $[\sqrt{3},\sqrt{5}]$. Define

$$
\theta_\alpha=1+6\alpha r(1-r),\qquad
p_\alpha=\frac{F(x)}{A\theta_\alpha}e^{-y/\theta_\alpha},
\qquad \alpha\in\{-1/2,0,1/2\}.
$$

All three distributions are positive on the cut and agree at both endpoints, even as functions of both velocity coordinates. They have $AP_0=F$ and $AP_1=\theta_\alpha F$. Setting $A\mathcal A=(1-\theta_\alpha)F$ satisfies the marginal balance. The measured endpoint difference is always $B_{<,1}-B_{<,2}=1$. The mirror term integrates to $1+\alpha$, so $\mathcal I=-\alpha$. The same endpoint distributions permit all three signs. This is a counterexample under the reduced conservation law, with no assertion that all three microscopic laws produce these profiles.

The [exact arithmetic tests](../scripts/heating/test_crossing_identities.py) reproduce these three signs and check the moving-cut identity in 1,620 polynomial cases with spatial gradients, a nonzero storage term in part of the grid, expansion and either sign of the prescribed force. They are checks of the derivation. Application to actual distributions is open.
