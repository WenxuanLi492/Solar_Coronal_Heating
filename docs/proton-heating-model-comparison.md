# When do three proton diffusion models predict different directions?

[ADR-0004](adr/0004-distinguish-cyclotron-resonant-and-stochastic-heating.md) selects three limiting models for the same proton population and the sign of their parallel particle flux as the first observational discriminant. This note derives when they predict motion in **opposite directions** across the same parallel velocity plane. The numerical example uses an analytical distribution and a prescribed dispersion relation. It supplies no observational threshold.

## 1. Set the same frame and distribution

In the [identifiability analysis](proton-heating-identifiability.md), $u$ points along the mean magnetic field. Here let $s=+1$ if the outward reference direction is along that field and $s=-1$ otherwise. Write $z=su$ for the signed outward coordinate, $w=v_\perp$, $y=w^2/2$, $p=2\pi f$ and $R=2\pi S$. Transform the parallel flux, wavenumber and phase speed by the same sign. An inward magnetic sector therefore changes the sign of the original $u$ interval used below. Keep the same velocity origin for all quantities.

Let $F_z=s\,2\pi J_u$ and $G=2\pi wJ_w$. Then

$$
R=-\partial_z F_z-\partial_y G,\qquad H_\perp=m_p wG .
$$

$F_z>0$ means transport toward larger $z$. On the $z<0$ side this moves protons toward less negative velocities. The sign describes motion in velocity space, independent of the direction of the bulk solar wind.

Consider outward waves on a single fundamental proton cyclotron branch with $k_z>0$, $0<\omega<\Omega_p$ and

$$
z=\frac{\omega-\Omega_p}{k_z}<0,\qquad
V_{\rm IC}(z)=\frac{\omega}{k_z}.
$$

Use $V_{\rm out}=v_A>0$ for the outward Alfvén frame in the plasma rest frame. A velocity origin shifted outward by $b$ changes $z$ and both speeds by $-b$. Transform the wave frequency by $-k_z b$ as well. For the following example assume $0<V_{\rm IC}(z)<v_A$ on the independently supported band.

## 2. The direction of diffusion depends on the local gradient

Consider diffusion with no drift and a nonnegative coefficient along each model's allowed direction. These restrictions are stronger than conservation alone. For a tangent with speed $V$ write $d=V-z$ and define

$$
L_V p=\partial_z p+d\,\partial_y p,\qquad
F_z=-\kappa_V L_Vp,\qquad G=dF_z,\qquad \kappa_V\geq0 .
$$

A positive scale factor from normalizing the tangent is absorbed into $\kappa_V$. The direction follows from the [quasilinear operator in Bowen et al., Eqs. 12–13](https://arxiv.org/html/2406.10446v1), which in $(z,w)$ is proportional to $w\,\partial_z+(V-z)\partial_w$ for $V>0$. The two curved models evaluate the same gradient along different tangents. Pure perpendicular diffusion has $F_z=0$ and $G=-\kappa_y\partial_y p$ with $\kappa_y\geq0$.

Where $\partial_y p<0$, the phase speed for which a tangent follows a local constant-density curve is

$$
V_*=z-\frac{\partial_z p}{\partial_y p}
=z-w\frac{\partial_z p}{\partial_w p}.
$$

Since $L_Vp=(V-V_*)\partial_y p$, the two tangents predict opposite signs when

$$
\boxed{V_{\rm IC}(z)<V_*(z,y)<v_A.}
$$

| Model | Sign of $F_z$ in this region | Sign of $H_\perp$ for $w>0$ |
| --- | ---: | ---: |
| Pure perpendicular diffusion | 0 | Positive |
| Dispersive resonant diffusion | Negative | Negative |
| Outward Alfvén-frame diffusion | Positive | Positive |

Strict signs assume positive diffusivity at the point. Where the waves are absent the resonant flux can vanish. In the resonant example protons **lose** perpendicular energy locally. Total particle work in the same frame has density $m_p(zF_z+G)=m_p VF_z$ per $dz\,dy$ for the tangent model. A loss in one band is compatible with a gain elsewhere. No sign here proves irreversible heating.

Use $L_Vp$ directly when estimating signs. Dividing by a nearly flat gradient can make $V_*$ unstable. When $\partial_y p$ changes sign, judge each directional derivative separately. A perpendicular plateau alone supplies no evidence for a loss or a gain.

## 3. From a local prediction to a quantity constrained by conservation

Choose a smooth, nonnegative, normalized velocity weight $a(z)$ inside a candidate band and let $\Phi(z)=-\int_z^\infty a(t)\,dt$. With complete coverage and vanishing external flux, define

$$
\mathcal A(z)=\int_0^\infty F_z(z,y)\,dy,\qquad
\mathcal J_a=\int a(z)\mathcal A(z)\,dz
=\int \Phi(z) R(z,y)\,dz\,dy .
$$

The last equality follows from integration by parts with $\Phi'=a$. For a narrow weight this measures the signed rate of crossing a plane of constant $z$ per unit volume. The [two-profile reduction](proton-heating-observability.md#two-profiles-for-the-integrated-tests) evaluates its radial average under the stated steady transport assumptions with $\alpha=\zeta\Phi$ and $\beta=0$. The selection weight must be fixed in the chosen frame or its derivatives included.

**What must hold for the table to apply to this observable?** The sign for each model must persist over its potentially active perpendicular range, with nonzero transport somewhere of nonzero weight, or the opposing contribution must be bounded. A local sign at the core peak is insufficient. At a finite cut the right side needs $+\int_{\partial D}\Phi\,\mathbf j\cdot\mathbf n\,d\ell$, where $\mathbf j=(F_z,G)$. The step extends into the negative tail even when $a$ has narrow support. Dropping unseen bins or simply windowing in $y$ introduces unmeasured fluxes. The [measurement conditions](proton-heating-observability.md#3-when-a-partially-observed-distribution-suffices) apply.

An observed positive or negative value can exclude a pure model that requires zero or the opposite sign under all allowed inputs. A value consistent with zero may reflect weak scattering, cancellation or limited sensitivity. It cannot establish pure perpendicular diffusion. A mixture can carry opposing parallel fluxes even while the total perpendicular power is positive. When the sign conditions fail, the [integrated moments and full contour tests](proton-heating-identifiability.md#5-comparing-the-three-limiting-cases) remain available under their own assumptions.

### Two ways to manufacture a false sign

**Partial coverage.** In dimensionless coordinates $-1\le z\le0$, $0\le y\le1$, set $a=1$, $\Phi=z$, $F_z=0$ and $G=y(1-y)$. This is pure perpendicular diffusion, for example with $p=2-y$ and $\kappa_y=y(1-y)$. Then $R=2y-1$. The full integral gives zero. Observing only $y<1/2$ and neglecting the cut gives $+1/8$, while observing only $y>1/2$ gives $-1/8$. The missing edge flux cancels either apparent signal exactly.

**Moving origin.** In a local time evolution, writing $z'=z-b(t)$ gives $F'_{z}=F_z-\dot b\,p$ at corresponding physical velocities. A separate fit of the core centre to every scan can therefore introduce either sign through the term $-\dot b\int a P_0\,dz$, where $P_0=\int p\,dy$. Include frame terms in the transport operator. The radial analogue also depends on the streaming speed.

## 4. An analytical example and a counterexample

For a single bi-Maxwellian centred at $z_0$ with thermal speeds $a_\parallel,a_\perp$, write

$$
p\propto\exp[-(z-z_0)^2/a_\parallel^2-2y/a_\perp^2],
\qquad \mathcal R=\frac{T_\perp}{T_\parallel}=\frac{a_\perp^2}{a_\parallel^2}.
$$

Then $V_*=(1-\mathcal R)z+\mathcal R z_0$. With $z_0=0$ the condition for opposite signs reduces to

$$
1+\frac{V_{\rm IC}(z)}{|z|}<\mathcal R<1+\frac{v_A}{|z|} .
$$

The lower limit is $\Omega_p/(\Omega_p-\omega)$ at fundamental resonance. It describes the sign for an individual resonant interaction. It does not predict a plasma's net growth rate after summing over species, modes or velocities.

For a calculable reference, prescribe the cold, parallel proton–electron branch in [Bowen et al. (2020), Eq. 9](https://arxiv.org/pdf/2005.11181#page=4). Define $x=k_z v_A/\Omega_p>0$, $q=V_{\rm IC}/v_A$ and $j=-z/v_A$. The branch and resonance give

$$
q=\frac{\sqrt{x^2+4}-x}{2},\qquad
\frac{\omega}{\Omega_p}=xq=1-q^2,\qquad
j=\frac{q^3}{1-q^2}.
$$

Since $j$ increases monotonically with $q$ on $(0,1)$, the lower anisotropy condition $\mathcal R>1/q^2$ and the upper condition give

$$
\boxed{\frac{1}{\sqrt{\mathcal R}(\mathcal R-1)}
<\frac{|z|}{v_A}<\frac{1}{\mathcal R-1}},
\qquad z<0,\quad \mathcal R>1 .
$$

Its dimensionless width is $1/[\sqrt{\mathcal R}(\sqrt{\mathcal R}+1)]$. Near isotropy the interval is far into the tail. At high anisotropy it moves toward the core and narrows. This is a check of geometry with a prescribed real frequency and a finite-temperature test population. It does not solve for a self-consistent hot-plasma dispersion relation.

| $\mathcal R$ | Candidate $z/v_A$ interval | Fraction of this ideal core in the interval for $\beta_\parallel=0.1$ |
| ---: | ---: | ---: |
| 2 | $(-1.000,-0.707)$ | 0.078% |
| 2.5 | $(-0.667,-0.422)$ | 2.82% |
| 3 | $(-0.500,-0.289)$ | 8.57% |
| 4 | $(-0.333,-0.167)$ | 16.00% |

Here $\beta_\parallel=a_\parallel^2/v_A^2$ for a proton-only mass density and $a_\parallel^2=2k_BT_\parallel/m_p$. The fractions are $[\operatorname{erf}(j_{\rm hi}/\sqrt{\beta_\parallel})-\operatorname{erf}(j_{\rm lo}/\sqrt{\beta_\parallel})]/2$ using unrounded endpoints. They describe the velocity distribution before applying wave support, instrument response or masks. They are neither detected count fractions nor heating fractions.

**Exact example.** At $x=5/6$, $q=2/3$, $\omega/\Omega_p=5/9$ and $z/v_A=-8/15$. With $\mathcal R=5/2$, $V_*/v_A=4/5$ is strictly between $2/3$ and $1$. The three signs in section 2 follow directly.

**Sensitivity to resolution.** Suppose only the anisotropy is uncertain, $\mathcal R\in[\mathcal R_{\min},\mathcal R_{\max}]$ with $\mathcal R_{\min}>1$, and each bin samples a range of normalized parallel speeds within $\epsilon$ of its centre $j_c$. A sufficient condition for the entire bin to give opposite signs for every admissible anisotropy is

$$
\frac{1}{\sqrt{\mathcal R_{\min}}(\mathcal R_{\min}-1)}+\epsilon
<j_c<\frac{1}{\mathcal R_{\max}-1}-\epsilon .
$$

Both endpoints decrease with anisotropy, so this is the intersection of the possible bands with a margin on both sides. For $2.5\pm0.25$ the interval before the resolution margin shrinks to $(8/15,4/7)$, only $4/105\simeq0.0381$ wide. The exact example above lies on its lower boundary. A full bin width of $4/105$ or more leaves no strictly interior bin in this illustration. This sufficient test presumes bounded response support. Real response tails, uncertainties in the velocity origin and wave speed, and non-Maxwellian gradients need their own bounds.

**How the ordering can disappear.** For a sum of drifting bi-Maxwellians, $V_*$ is the average of the individual $V_{*,i}$ with local weights proportional to $p_i/a_{\perp i}^2$. At the same point, an isotropic zero-drift component with 20% of this gradient weight moves $V_*/v_A$ from $0.8$ to $0.64$. Both curved models then give positive $F_z$. The local weight depends on the densities, widths and drifts of the components. In [Klein et al. (2026), interval I](https://doi.org/10.1007/s11207-026-02756-5), fitted and observed-distribution models gave opposite net wave energy exchange signs. Their comparison concerns wave growth and damping. It cautions against using a fitted core as the measured sign in this test.

## 5. How to keep the wave constraint independent

A signed, populated resonance branch is a prerequisite for a conditional sign prediction. For a spacecraft frequency $f_{\rm obs}>0$, use $\omega>0$ in the plasma frame and enumerate compatible roots of

$$
\pm 2\pi f_{\rm obs}=\omega(\mathbf k)+\mathbf k\cdot(\mathbf V_{\rm plasma}-\mathbf V_{\rm sc}).
$$

A negative signed spacecraft frequency reverses the observed handedness. Consider both propagation directions and the fast magnetosonic branch as a competing identification of the wave. The magnetic variance axis alone has a sign ambiguity. See [Shankarappa et al., Eqs. 2–4 and Figure 3](https://arxiv.org/html/2407.02708v1) and [Bowen et al., section 3](https://arxiv.org/pdf/2005.11181#page=4). A mode identification is a constraint on the waves present. It does not assign the measured heating to that mode.

Where simultaneous and independently calibrated electric and magnetic measurements exist, a nearly parallel transverse plane wave permits an additional check. Let $P$ project onto measured electric components, $\hat{\mathbf b}$ point along the mean field and $\mathbf U=\mathbf V_{\rm plasma}-\mathbf V_{\rm sc}$. With $V_\parallel$ signed along the field, predict

$$
P\delta\mathbf E_{\rm sc}
\simeq -P\big[(\mathbf U+V_\parallel\hat{\mathbf b})\times\delta\mathbf B\big].
$$

Include calibration, projection and flow uncertainties. A poorly projected transverse field or a dominant convective term can hide a difference in phase speed even when propagation direction is clear. [Jebaraj et al. (2026), Appendix B](https://arxiv.org/html/2608.12606v1) discuss the low-frequency ambiguity in a shock precursor. Avoid calibrating the same data against an assumed branch and then testing that branch with the fitted gain.

Hot species, beams and drift can change the dispersion relation. Recompute the resonant $z$ and $V_{\rm IC}(z)$ together across credible branches. Propagate uncertainty if the proton distribution enters the wave solution. Where wave power, direction or the mapping is unresolved, retain that ambiguity. For a robust sign difference, the full plausible range of $L_{V_{\rm IC}}p$ must be positive and that of $L_{v_A}p$ negative over the contributing population, or an integral bound must give the same conclusion. The frequency and velocity ranges must be constrained before looking at the measured sign of $\mathcal J_a$.

### What this repository already contains

- The [G6 spectrum calculation](../scripts/catalog/04_run_closure_and_ode_array.py#L439) reduces signed spectral information to a peak absolute polarization. Its [perpendicular wavenumber](../scripts/catalog/04_run_closure_and_ode_array.py#L412) cannot supply the required signed parallel wavenumber. The [frequency convention](../scripts/catalog/04_run_closure_and_ode_array.py#L1284) uses Hz, so $\Omega_p=2\pi f_{ci}$.
- The [G7 shape comparison](../scripts/topology/phase_space_tda.py#L445) uses constant trial centres. It does not compare a dispersive branch against a fixed Alfvén frame. The [core thermal speed](../scripts/topology/03_run_d5_phase_space_tda_array.py#L270) uses the scalar core temperature. Substituting it directly for $a_\parallel$ would misplace the core in the example above.
- Use a common field sign, reference velocity and mass convention. The [G5 density and velocity fields](../scripts/catalog/02_calibrate_and_pfss_array.py#L466) include alpha particles. The field named **va_rtn** is their velocity. The [G7 speed estimate](../scripts/topology/03_run_d5_phase_space_tda_array.py#L226) uses a scaled proton density with a floor, whereas [G6](../scripts/catalog/04_run_closure_and_ode_array.py#L227) includes an alpha contribution to the mass density. In a multi-ion plasma distinguish the proton inertial length from the total-mass Alfvén speed divided by $\Omega_p$.
- The [catalogue](../scripts/catalog/01_ingest_catalog_e10_e24.py#L332) lists magnetic fields and proton measurements. It does not specify a synchronized transverse electric field for this check.

## 6. Observational feasibility

The [PSP feasibility audit](../reports/heating/01-psp-sign-feasibility.md) tests sampling and wave compatibility in E10 and E11. These are checks on a model prediction. The [single-trajectory ambiguity](proton-heating-observability.md#even-the-sign-can-be-ambiguous) persists even with complete angular coverage and unchanged low-order moments. A time-dependent alternative that gives the same spacecraft samples can reverse the crossing rate.

Test whether any common, independently wave-supported velocity band retains opposite predicted signs once distribution gradients, transport, finite coverage and model uncertainties are propagated. Compare with $\mathcal J_a$ only if this feasibility check passes. Use separate observations for selection and testing where justified, or propagate the covariance between the gradient, band and residual. A fit to a selected gradient cannot serve as an independent measurement of the resulting flux.

If the ideal models remain indistinguishable, report the cause. Examples include lack of wave constraints, opposite gradients within the same perpendicular integral, incomplete velocity coverage or a residual consistent with zero. None of these outcomes justifies choosing a mechanism by default.

### Algebra checks

For $q=m/40$ with $m=1,\ldots,39$ and $\mathcal R=n/20$ with $n=2,\ldots,120$, direct evaluation of the directional derivatives agreed with the band criterion for all 4,641 rational pairs, including equality cases. Reversing the field axis or translating the common velocity origin preserved the physical results. The grid is an algebra check and carries no statistical weight. The crossing identity was also checked by integrating $F_z=t^i y^j(1-t)$ and $G=t^i y^j(1-y)$ on the unit square in $(t,y)$ with $t=z+1$ and $\Phi=t^k-1$ for $i,j=1,\ldots,11$ and $k=1,\ldots,5$.
