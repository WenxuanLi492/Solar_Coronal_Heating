# Which protons gain perpendicular energy?

[ADR-0004](adr/0004-distinguish-cyclotron-resonant-and-stochastic-heating.md) selects the velocity-space heating distribution as the primary discriminant. This note derives what a comparison could measure. The examples are analytical illustrations. No event, estimator or cutoff is fixed here.

## 1. A proton can turn without gaining energy

Consider a fixed inertial frame moving with the mean proton flow of a small, approximately uniform plasma parcel. Write the proton velocity in that frame as $\mathbf v$, with signed component $u=v_\parallel$ along the local mean field and speed $w=v_\perp\geq 0$ across it. Use fields in the same frame and SI units. Taking the scalar product of the Lorentz equation with $\mathbf v$ gives

$$
m_p\dot{\mathbf v}=e(\mathbf E+\mathbf v\times\mathbf B),
\qquad
\frac{d}{dt}\left(\frac{m_p v^2}{2}\right)=e\mathbf v\cdot\mathbf E.
$$

The magnetic force can turn the velocity while doing zero total work. The electric field can give energy to a proton during one part of its orbit and take it back later. The question is which interactions leave a net gain after averaging. Changes in perpendicular energy can also come from redistribution between parallel and perpendicular motion. A heating claim therefore needs the corresponding energy budget and tests for reversible evolution.

## 2. Two ways for the work to accumulate

### Ion cyclotron resonance selects parallel velocity

For a nearly parallel, left-hand ion cyclotron wave, take positive $k_\parallel$ along the chosen field axis, positive plasma-frame frequency $\omega$, and proton gyrofrequency $\Omega_p=eB_0/m_p>0$. For the fundamental resonance the relative phase evolves at approximately

$$
\dot{\psi}=\omega-k_\parallel u-\Omega_p.
$$

Near zero phase drift, successive turns sample a similar phase of the wave. The resonant velocity is

$$
u_{\rm res}=\frac{\omega-\Omega_p}{k_\parallel}.
$$

For example, $\omega=0.6\,\Omega_p$ and $k_\parallel=0.8\,\Omega_p/v_A$ select $u_{\rm res}=-0.5\,v_A$. Reversing the propagation direction reverses the resonant side for this convention. This is a kinematic example. A real comparison needs the wave dispersion, propagation direction, power, resonance width and gradients of the proton distribution. The sign of the net transfer can reverse if protons drive the waves.

**Observable prediction.** Infer a band of resonant $u$ from the waves, then ask whether the signed energy transfer concentrates there. A range of waves can select a range of speeds. This condition alone fixes no universal peak in $w$. See [Bowen et al.](https://arxiv.org/html/2406.10446v1) for wave and proton measurements and [Huang & Howes](https://arxiv.org/abs/2507.19436) for a calculation of the velocity-space signature.

### Stochastic heating depends on fluctuations sampled over a gyro-orbit

The orbit radius and first adiabatic invariant are

$$
\rho(w)=\frac{w}{\Omega_p},\qquad
\mu=\frac{m_p w^2}{2B}.
$$

In slowly varying, sufficiently smooth fields, $\mu$ is approximately conserved. Strong fluctuations across a gyro-orbit can disrupt this regular motion. In a low-frequency stochastic heating model the relevant quantity is the fluctuation amplitude at the orbit scale relative to $w$,

$$
\epsilon(w,t)=\frac{\delta v_{\rho(w)}(t)}{w}.
$$

A representative low-$\beta$ model for $w>0$ uses the scaling

$$
D_{ww}^{\rm SH}(w,t)\ \propto\
\frac{\Omega_p}{w}\,\delta v_{\rho(w)}^3(t)
\exp[-c_2/\epsilon(w,t)].
$$

Here $\delta v_{\rho(w)}$ denotes a nonnegative amplitude and $c_2>0$ is model dependent. For fixed $w$ and $B_0$, doubling the amplitude multiplies the cubic factor by eight and weakens the exponential suppression. Short bursts can matter disproportionately. Averaging the predicted diffusion over the bursts and using a single rms amplitude can give different results.

**Observable prediction.** Evaluate the fluctuation amplitudes on the scales sampled by different $w$, preserve their intermittency and predict the resulting energy transfer. This model has no requirement for a narrow band at $u_{\rm res}$. Other physics can introduce dependence on $u$. See [Chandran et al.](https://arxiv.org/abs/1001.2069), [Bowen et al.](https://journals.aps.org/prl/abstract/10.1103/rxd8-22m9) and [Ervin et al., equations 2–3](https://arxiv.org/html/2607.11880v1).

## 3. From a velocity distribution to a rate of energy gain

For a gyrotropic distribution $f(u,w)$ the density is $n_p=2\pi\int du\int_0^\infty w f\,dw$. A snapshot gives the number of protons in each velocity range. Estimating transfer requires dynamics.

One possible convention uses the velocity-space particle fluxes $J_u$ and $J_w$ of a specified process. After separating bulk transport, expansion and other terms, its contribution to the kinetic equation has the conservative form

$$
(\partial_t f)_{\rm proc}=-\partial_u J_u-\frac{1}{w}\partial_w(wJ_w).
$$

Multiply by $m_pw^2/2$ and integrate with measure $2\pi w\,dw\,du$. The parallel divergence integrates to zero if the flux vanishes as $u\to\pm\infty$. At fixed $u$ the perpendicular term becomes

$$
-\pi m_p\int_0^\infty w^2\partial_w(wJ_w)\,dw
=-\pi m_p[w^3J_w]_0^\infty+2\pi m_p\int_0^\infty w^2J_w\,dw.
$$

If the remaining boundary term vanishes, the perpendicular power per unit volume is

$$
Q_\perp=\int_{-\infty}^{\infty}du\int_0^\infty dw\,
\underbrace{2\pi m_p w^2 J_w(u,w)}_{H_\perp(u,w)}.
$$

The factor $w^2$ contains one $w$ from the cylindrical measure and one from the derivative of perpendicular energy. $H_\perp$ is the signed work density in this flux convention. The energy content of a fixed velocity bin can also change as particles enter or leave it. Retain those boundary fluxes when interpreting a limited field of view. A different local assignment of transfer can give a different peak even at the same total power.

For example, a diffusive flux has $J_w=-D_{ww}\partial_w f-D_{wu}\partial_u f$. A resonance model may require the cross term. For a simple reduction, suppose the cross contribution vanishes on integration over $u$ at every $w$, and $D_{ww}$ depends on $w$ alone. Define $f_\perp(w)=\int f(u,w)\,du$. Then

$$
h_\perp(w)=\int H_\perp(u,w)\,du
=-2\pi m_p w^2D_{ww}(w)\frac{df_\perp}{dw},
\qquad Q_\perp=\int_0^\infty h_\perp(w)\,dw.
$$

In the general case, integrate the flux itself over $u$. Multiplying two separately integrated functions need not reproduce the integral of their product. The diffusion coefficient alone cannot locate the heating peak.

Compare the **same energy moment** on both sides. A total kinetic energy calculation includes parallel work as well as perpendicular work. Binning total work by $w$ still includes parallel work. For the convention above, $Q_\perp$ has units of W m$^{-3}$. Its time integral gives energy per unit volume. If $x=w/v_{\rm th,\perp}$, use $dQ_\perp/dx=v_{\rm th,\perp}h_\perp(xv_{\rm th,\perp})$ for a fixed thermal speed. Use the same bin coordinate, normalization, time interval and instrument coverage in each comparison.

## 4. A simple test of what a projection loses

Imagine two possible distributions of perpendicular power over velocity bins. Each entry is integrated power in the same arbitrary units. The signs refer to $u$ in a common field-aligned frame.

| Example | Lower $w$, negative $u$ | Lower $w$, positive $u$ | Higher $w$, negative $u$ | Higher $w$, positive $u$ |
| --- | ---: | ---: | ---: | ---: |
| A | 7 | 1 | 2 | 0 |
| B | 4 | 4 | 1 | 1 |

Both give 8 units in the lower speed bin, 2 in the higher one and 10 in total. Yet A puts 9 units on the negative-$u$ side and B puts 5 there. A one-dimensional profile would miss the difference. Such an asymmetry alone would not identify a mechanism either. For example, an instrument that loses part of one hemisphere could mimic it.

## 5. What would make the comparison informative?

- The primary target is $H_\perp(u,w)$. Keep signed $u$ to test the resonant band. The secondary profile $h_\perp(w)$ supports literature comparisons of shape, peak and absolute power over a common velocity range.
- Establish [what the measurements can constrain](proton-heating-inversion.md) independently of either candidate heating law. Inferring a full map requires extra information about the particle flux. Check source stability, radial gradients, expansion, measurement noise and recoverability. The G7 shell fit measures shape and by itself supplies no power in W m$^{-3}$.
- Compare observations and predictions with a common transfer convention and instrument response. Propagate shared errors when the models and empirical estimate use the same distribution. Report a restricted range as partial coverage. A positive transfer alone also leaves open whether the energy thermalizes irreversibly.
- Allow predictions to overlap or both to fail. [Johnston et al.](https://journals.aps.org/prl/abstract/10.1103/rp85-hhg4) describe a possible continuum. In one PSP stream, [Ervin et al., Figure 3](https://arxiv.org/html/2607.11880v1) reported a peak near $1.1v_{\rm th,\perp}$ for the empirical estimate and near $2.5v_{\rm th,\perp}$ for their wave model. Their figure rescales the wave curve by a factor of 1,000. Neither the peak separation nor the display scaling defines a rule for other streams.
