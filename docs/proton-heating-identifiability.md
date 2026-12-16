# Which features of proton heating are identifiable?

[ADR-0004](adr/0004-distinguish-cyclotron-resonant-and-stochastic-heating.md) keeps the two-dimensional perpendicular work distribution as the physical target. This note asks which parts have to agree between all explanations of the same observations. It separates three questions.

1. Can a spacecraft constrain the change in a proton population due to the processes of interest?
2. If that change were known exactly, would it determine where perpendicular work occurred?
3. If the work were known, would it identify the heating mechanism?

**Main result.** Given the exact kinetic residual and closed boundaries, conservation fixes the perpendicular power summed over all parallel velocities at each perpendicular speed. A peak confined to a parallel velocity band can move between equally valid solutions. We can still test whether particles cross a family of curves that a proposed interaction should preserve. Two mechanisms that preserve the same curves can pass the same test.

The [three limiting cases](#5-comparing-the-three-limiting-cases) are fixed in ADR-0004. The [model comparison](proton-heating-model-comparison.md) examines when their predictions differ. No Parker Solar Probe interval has yet been shown here to meet the required conditions. The [observational analysis](proton-heating-observability.md) treats spacecraft motion and partial coverage.

## 1. Which averages of the map are fixed?

Use the [flux convention](proton-heating-in-velocity-space.md) with $u=v_\parallel$ along the mean field, $w=v_\perp$ and $y=w^2/2$ (perpendicular energy per unit mass). The change of variables $dy=w\,dw$ removes the cylindrical integration weight. Define

$$
p=2\pi f,\qquad R=2\pi S,\qquad F=2\pi J_u,\qquad G=2\pi wJ_w .
$$

Here $p\,du\,dy$ is number density and $R\,du\,dy$ is its rate of change after accounting for transport and other sources. The kinetic equation and perpendicular work become

$$
R=-\partial_u F-\partial_y G,\qquad
H_\perp(u,w)\,du\,dw=m_pG(u,y)\,du\,dy .
$$

For a dimensionless weight $a(u,y)$, write $T_a=m_p\int aG\,du\,dy$. This has units of power per volume. Fix a rectangular domain with known normal particle flux, or the full half-plane with a regular axis and sufficiently fast decay. Allow arbitrary smooth interior fluxes consistent with $R$.

**Criterion.** Under these assumptions, $T_a$ is identifiable precisely when $a$ is independent of $u$ almost everywhere.

- **Sufficiency.** For $a=a(y)$ choose $W'(y)=m_p a(y)$. Integration by parts gives $T_a=\int W R\,du\,dy+\int_{\partial D} W\,\mathbf j\cdot\mathbf n\,d\ell$ with $\mathbf j=(F,G)$. The boundary integral uses the outward flux in the chosen coordinates.
- **Necessity.** Add $(\delta F,\delta G)=(\partial_y\psi,-\partial_u\psi)$ for any smooth $\psi$ supported in the interior. This preserves $R$ and every boundary flux. It changes the target by $m_p\int\psi\,\partial_u a\,du\,dy$. This vanishes for every $\psi$ only if $\partial_u a=0$, including in the distributional sense for sharp bands.

In fact, any smooth compact redistribution $\delta G$ with zero integral over $u$ at every $y$ can be produced this way by setting $\psi(u,y)=-\int_{-\infty}^{u}\delta G(x,y)\,dx$. Its size is unrestricted by conservation alone. Additional physical constraints can narrow that freedom.

Thus $h_\perp(w)=\int H_\perp\,du$ and $Q_\perp=\int h_\perp\,dw$ are fixed in the closed case. For the full range, $Q_\perp=m_p\int yR\,du\,dy$. The work in a resonance band, its fraction of the total and its peak location generally remain ambiguous. With unknown flux through the edges even the projected profile may be ambiguous. The [finite-boundary identity](proton-heating-inversion.md#3-what-survives-integration) shows the missing terms.

## 2. Test motion across curves

Let $L(u,y)$ label a set of curves. With zero external boundary flux, the signed particle flow toward larger $L$ across level $s$ is

$$
\Gamma_L(s)=-\int_{L<s} R\,du\,dy .
$$

This follows by integrating the conservation equation over the sublevel region. If a candidate process moves particles only along the curves, $\Gamma_L(s)=0$ for every complete level. Equivalently, $\int \chi(L)R\,du\,dy=0$ for every smooth admissible test window $\chi$. A single zero integral could conceal cancellations.

| Level label | What is being counted | Prediction of a restricted model |
| --- | --- | --- |
| $u$ | Particles below a parallel velocity | Pure perpendicular diffusion gives $\Gamma_u=0$. |
| $y$ | Particles below a perpendicular energy | $m_p w\Gamma_y(w^2/2)=h_\perp(w)$ for the full parallel range. |
| $C_V$ below | Particles inside a specified family of scattering curves | Pure transport tangent to those curves gives $\Gamma_{C_V}=0$. |

For one parallel ion cyclotron wave branch with a unique signed resonant phase speed $V(u)=\omega/k_\parallel$ at each relevant $u$, define

$$
d(u)=V(u)-u,\qquad C_V=y+\int_{u_*}^{u}[x-V(x)]\,dx .
$$

The reference $u_*$ only sets the zero of $C_V$. Local elastic scattering in the resonant wave frame gives $G=dF$, since $\nabla C_V=(-d,1)$. This is the geometry of the [resonant surfaces of Isenberg, Maruca & Kasper (2013)](https://doi.org/10.1088/0004-637X/773/2/164). For constant $V$, the curves are circles in $(u,w)$ centred at $(V,0)$, restricted to $w\geq0$. For dispersive $V(u)$ the integral matters. Substituting $V(u)$ into a circle equation would introduce a spurious $V'(u)$ term.

[Isenberg (2004), paragraphs 38 and 58–60](https://doi.org/10.1029/2002JA009449) used complete shell integrals in a kinetic model. See also the [published correction](https://doi.org/10.1029/2004JA010524). The conservation test derived above only assumes tangency and the specified boundary conditions. It does not require a flat distribution along a curve. The [G7 shell statistic](../scripts/topology/phase_space_tda.py#L422) measures variation in the distribution along trial curves. A small variation by itself cannot measure the flow across a curve.

Fix the branch, its populated resonance range, the field sign and uncertainty from independent wave information. If a curve leaves the applicable range, account for the flux at the cut. Multiple phase speeds at a given $u$ can violate tangency. With [resonance broadening](https://doi.org/10.1088/0067-0049/213/1/16), check whether several scattering directions contribute.

**Flux across a scattering curve.** Write $A(u)=\Gamma_u(u)=\int F(u,y)\,dy$ and $B_V(c)=\Gamma_{C_V}(c)$, using closed boundaries. The transformation $(u,y)\mapsto(u,c=C_V)$ has unit Jacobian. Both velocity components enter the flux across a surface of constant $c$. Integrating that flux gives

$$
B_V(c)=\int \left(G(u,y(u,c))-d(u)F(u,y(u,c))\right)du,
$$

$$
m_p\int B_V(c)\,dc=Q_\perp-m_p\int d(u)A(u)\,du .
$$

Integrate only over the physical part of the contour. The last equality supplies a consistency check on signs, units and coverage. Under complete coverage the two pure limits cannot **both** explain the same residual with nonzero $Q_\perp$. Pure perpendicular transport requires $A=0$, whereas pure tangential transport requires $B_V=0$. Satisfying both forces $Q_\perp=0$. Rejecting one limit still leaves other processes possible.

**A sign check.** If $F=0$ and $G=-D_{yy}\partial_y p$ with $D_{yy}\geq0$ and $\partial_y p\leq0$, then $B_V(c)\geq0$. The population inside $C_V<c$ must decrease wherever this outward flux has a positive integral. Pure tangent motion preserves that population. Verify monotonicity on the curve before using the sign. Beams or plateaus can weaken this test.

## 3. What can be reconstructed under explicit physical assumptions?

**One prescribed direction.** In $(u,c=C_V)$ define $X=F$ and $Y=G-dF$, evaluated at $y=c-\int_{u_*}^u [x-V(x)]\,dx$. Then

$$
R=-\partial_u X\big|_c-\partial_cY,\qquad
H_\perp\,du\,dw=m_p(dX+Y)\,du\,dc .
$$

On a connected segment a pure tangent model has $Y=0$ and hence

$$
X(u,c)=X(u_0,c)-\int_{u_0}^u R(s,c)\,ds .
$$

A pure perpendicular model has $X=0$ and $Y(u,c)=Y(u,c_0)-\int_{c_0}^c R(u,s)\,ds$. In each case one independent endpoint flux per connected segment fixes the candidate map. The other endpoint provides a check. A gap splits the segment. Regularity at $w=0$ implies $G=0$ there, which fixes $X=0$ for the pure tangent model only if $d\ne0$.

For diffusion with a finite nonnegative coefficient and no drift, also require $X(\partial_u p)_c\leq0$ in the tangent case or $Y\,\partial_c p\leq0$ in the perpendicular case. The corresponding flux must vanish where the directional derivative of $p$ vanishes. These are necessary checks. A mechanism still needs to predict the magnitude, support and evolution of the flux.

**Two directions.** If the only contributions are one tangent and one purely perpendicular flux, $X$ is the parallel flux of the tangent component and $Y$ is the perpendicular component's flux in $y$. The projected powers follow from the two crossing rates

$$
P_{\rm tan}(u)=m_p d(u)A(u),\qquad P_{\rm perp}(c)=m_p B_V(c).
$$

The second projection is per unit $c$, distinct from the literature profile per unit $w$. The integrals of the two projections sum to $Q_\perp$. Other fluxes invalidate this attribution. A residual after subtracting one component cannot be assigned automatically to the other.

**A four-cell counterexample.** Take $d>0$ and four equal-volume cells ordered by $(u,c)$. Choose the spacing so that increasing $u$ at fixed $c$ or increasing $c$ at fixed $u$ raises $y$ by one unit. The entries are integrated cell values in arbitrary units.

| Cell | Position | Population | Net change per unit time |
| --- | --- | ---: | ---: |
| A | Low $u$, low $c$ | 3 | −1 |
| B | High $u$, low $c$ | 2 | 0 |
| C | Low $u$, high $c$ | 2 | 0 |
| D | High $u$, high $c$ | 1 | +1 |

Send a fraction $t$ of the unit flow along A → B → D and $1-t$ along A → C → D. Every edge goes down the population gradient. Both $t=1/4$ and $t=3/4$ use positive conductances on every edge, give the same changes, and have the same positive work in each direction. Yet the proportion of tangent work done at low $c$ changes from 25% to 75%. Even imposing downhill diffusion and knowing both projected powers leaves the local allocation open.

## 4. When the mechanisms predict nearly the same motion

Purely perpendicular diffusion is a restricted stochastic heating model. [Ervin et al. (2026, preprint), introduction, footnote 1](https://arxiv.org/html/2610.24296v1) argue that under strong imbalance, stochastic heating by nearly nondispersive outward fluctuations may also conserve energy approximately in the outward Alfvén frame. This is a conditional physical argument. The direction of motion by itself could then agree with resonant scattering. Use the signed outward Alfvén velocity along the chosen field axis.

For a flux tangent to a second family with speed $V_2$, the flow across the first family with speed $V_1$ is

$$
B_{V_1}(c)=\int [V_2(u)-V_1(u)]F(u,y_1(u,c))\,du .
$$

If the speeds coincide on the populated region, both families have identical tangent directions. With unrestricted amplitudes they can produce identical maps. Different speeds can also yield cancellation. At fixed parallel flux the difference in integrated perpendicular powers is

$$
Q_2-Q_1=m_p\int [V_2(u)-V_1(u)]A(u)\,du .
$$

A small signed difference does not guarantee equal contour profiles. If the curves cannot be separated within measurement and transport errors, seek independent predictions of wave power, resonance support, fluctuation intermittency or field–particle work. Report which idealized laws survive. The geometry alone cannot settle the microscopic origin.

## 5. Comparing the three limiting cases

Use the same residual and range in every column. Define $V_{\rm IC}(u)$ from a dispersive ion cyclotron branch and $V_{\rm out}$ as the signed outward Alfvén speed. At a fixed location with zero boundary flux and $\int R\,du\,dy=0$, define

$$
M[V]=m_p\int C_V R\,du\,dy
=Q_\perp-m_p\int [V(u)-u]A(u)\,du,
$$

$$
\Delta=m_p\int [V_{\rm IC}(u)-V_{\rm out}]A(u)\,du .
$$

| Proposed motion | Necessary profile constraint | $M[V_{\rm IC}]$ | $M[V_{\rm out}]$ |
| --- | --- | ---: | ---: |
| Purely perpendicular | $A(u)=0$ | $Q_\perp$ | $Q_\perp$ |
| Along the dispersive resonant curves | $B_{V_{\rm IC}}(c)=0$ | $0$ | $\Delta$ |
| Along outward Alfvén-frame energy curves | $B_{V_{\rm out}}(c)=0$ | $-\Delta$ | $0$ |

These columns share the same data and obey $M[V_{\rm out}]-M[V_{\rm IC}]=\Delta$ identically. Count them as correlated constraints. If $\Delta$ is consistent with zero, the two integrated moments alone may fail to separate the two curved paths. Check the profile constraints, where opposite signs need not cancel. If the coverage required by the full moments is unavailable, use [complete bands or bounded windows](proton-heating-observability.md#3-when-a-partially-observed-distribution-suffices) and derive the corresponding edge terms.

For constant $V$, $M[V]=Q_\perp+Q_\parallel-V\dot P_\parallel$, with $Q_\parallel=(m_p/2)\int u^2R\,du\,dy$ and $\dot P_\parallel=m_p\int uR\,du\,dy$. A separate recentering of each scan can hide the momentum transfer. Track the change of velocity origin in the transport calculation.

In the [illustrative wave example](proton-heating-in-velocity-space.md), suppose the parallel flux is concentrated near $u=-0.5v_A$ and positive there. For $V_{\rm IC}=0.75v_A$ and $V_{\rm out}=v_A$, the two tangent predictions for $Q_\perp$ at the same $A$ are approximately $1.25$ and $1.50$ times $m_p v_A\int A\,du$. The detectable difference depends on the actual branch, flux and correlated errors. These numbers are illustrative.
