# Solar Coronal Heating Investigation

Shared scientific and domain vocabulary for our observational and physical-modeling investigation of quiescent solar coronal heating mechanisms.

## Physical Regimes

**Coronal Regime**:
One of the three primary magnetic-topology domains of the solar corona—**Open-Field Coronal Hole**, **Closed-Field Active-Region Loop**, or **Quiet-Sun Network**—whose distinct field geometry and plasma beta govern how energy is transported and dissipated.
_Avoid_: Solar region, coronal zone

**Open-Field Coronal Hole**:
A **Coronal Regime** of open magnetic field lines expanding into interplanetary space that acts as the source of the fast (and emerging) solar wind.
_Avoid_: Open corona, solar wind region

**Closed-Field Active-Region Loop**:
A **Coronal Regime** of magnetically closed, high-field plasma arches rooted in active regions that sustain multi-million-kelvin temperatures against radiative and conductive losses.
_Avoid_: Active region, magnetic loop, coronal arch

**Quiet-Sun Network**:
A **Coronal Regime** outside active regions and large coronal holes characterized by mixed-polarity magnetic network lanes, small-scale brightenings, and strong chromosphere–transition-region–corona mass and energy coupling.
_Avoid_: Background Sun, quiet corona

## Heating Mechanisms

**Quiescent Coronal Heating**:
The sustained physical energy supply maintaining the million-kelvin solar corona outside impulsive major eruptions (M/X-class flares and coronal mass ejections).
_Avoid_: Solar heating, coronal activity

**AC Heating**:
**Quiescent Coronal Heating** driven by photospheric perturbations faster than the coronal Alfvén transit time, injecting MHD waves (such as Alfvén, kink, or magnetoacoustic modes) that dissipate via turbulence, resonant absorption, phase mixing, or kinetic damping.
_Avoid_: Wave heating (when imprecise about timescale), Alfvén heating

**DC Heating**:
**Quiescent Coronal Heating** driven by photospheric footpoint motions slower than the coronal Alfvén transit time, stressing magnetic fields into current sheets that dissipate via magnetic reconnection, braiding-induced nanoflares, or interchange reconnection.
_Avoid_: Reconnection heating (when imprecise about timescale), flare heating

**Basal Seeding**:
The coronal-base injection process ($1.0\text{–}2\,R_\odot$) supplying mass, open-flux plasma, and initial Poynting or kinetic energy into an **Open-Field Coronal Hole**—either continuously via convective wave driving or intermittently via network interchange reconnection—distinct from how that energy later thermalizes.
_Avoid_: Source heating, footpoint driving

**Coronal Dissipation**:
The physical conversion of propagating electromagnetic, wave, or current-sheet free energy into irreversible non-adiabatic plasma heating and bulk wind work along a magnetic flux tube (**AC Heating** turbulent/kinetic damping vs. **DC Heating** local reconnection-exhaust thermalization).
_Avoid_: Local heating, downstream damping

**Ion Cyclotron Resonant Heating**:
Net transfer of wave energy to ion thermal motion through resonance between the wave frequency experienced by an ion and its gyrofrequency or a harmonic. The resonant ions depend on the wave dispersion and their velocity parallel to the magnetic field.
_Avoid_: Cyclotron wave occurrence, perpendicular temperature anisotropy

**Stochastic Heating**:
Perpendicular ion heating by low-frequency fluctuations at scales comparable to the ion gyroradius. Sufficiently strong fluctuations disrupt the approximate conservation of the ion magnetic moment and allow diffusion in perpendicular energy.
_Avoid_: **Spontaneous Stochasticity**, intermittency alone

**Helicity Barrier**:
A kinetic cascade bottleneck in low-beta, strongly imbalanced Alfvénic turbulence (`β_i ≲ 0.5`, `|σ_c| ≳ 0.4`) that suppresses energy transfer to electron scales and diverts fluctuation power into ion-cyclotron resonance and perpendicular proton **Coronal Dissipation**.
_Avoid_: Turbulence cutoff, cyclotron barrier

**Freeze-In Composition**:
Heavy-ion charge-state ratios (such as `O⁷⁺/O⁶⁺` and `C⁶⁺/C⁵⁺`) and elemental FIP biases fixed in the low corona (`~1.5–3 R_☉`) once expansion outpaces ionization and recombination, serving as evolution-invariant tracers of **Basal Seeding**.
_Avoid_: In-situ ionization temperature, chemical proxy

## Validation Concepts

**Energy-Budget Closure**:
A quantitative accounting within a defined **Coronal Regime** and spacetime volume comparing inferred energy input flux (e.g., Poynting flux, wave flux, or magnetic free-energy release) against observed coronal radiative, conductive, and kinetic/enthalpy loss rates with explicit uncertainty bounds.
_Avoid_: Energy balance check, heating estimate

**Flux-Tube Energy Conservation**:
The radially invariant area-normalized total energy flux (`F_tot(r) = (B_0 / B_r) [F_K + F_H + F_G + F_W + F_q]`) along an expanding **Open-Field Coronal Hole** stream, enabling direct two-spacecraft **Energy-Budget Closure**.
_Avoid_: Radial Bernoulli check, wind flux balance

**Competing-Mechanism Discriminant**:
An observable, quantitative physical signature whose predicted value or scaling differs cleanly between **AC Heating** and **DC Heating** (or against a specified null hypothesis), allowing observational falsification.
_Avoid_: Heating proxy, mechanism indicator

**Velocity-Space Heating Distribution**:
The signed contribution of each velocity range to the rate of change of proton random kinetic energy due to a specified physical process. For perpendicular heating, its integral over all velocities gives the net perpendicular energy gain per unit volume and time.
_Avoid_: Proton velocity distribution, energy spectrum, diffusion coefficient alone

**Identifiability**:
Under stated assumptions, a physical quantity is structurally identifiable if all admissible solutions that produce the same exact observations give it the same value. Practical identifiability concerns how tightly the actual measurements constrain that value given sampling, noise and uncertainty in the assumptions.
_Avoid_: Uniqueness of a regularized fit, goodness of fit

**Corotation Dwell**:
A near-perihelion orbital interval where a spacecraft's heliographic angular velocity nearly matches solar rotation, sweeping slowly across an **Open-Field Coronal Hole** so spatial **Basal Seeding** structures (such as supergranulation funnels) are resolved without rapid orbital aliasing.
_Avoid_: Slow longitude scan, hover pass

## Geometric & Topological Concepts

**Spontaneous Stochasticity**:
The breakdown of classical magnetic flux-freezing in rough turbulent vector fields (`h ≤ 1/3`) where magnetic field lines split non-uniquely and reconnect independent of vanishing resistivity, unifying inertial-range MHD cascade dynamics with fast **DC Heating** reconnection.
_Avoid_: Anomalous resistivity, resistive diffusion

**Multifractal Singularity Spectrum**:
The scale-localized distribution of local Hölder regularity exponents (`D(h)`) of perpendicular magnetic fluctuations, quantifying field-line smoothness across the Onsager (`h = 1/3`) and Lipschitz (`h = 1`) thresholds alongside intermittent current-sheet filling fractions.
_Avoid_: Power-spectrum slope, simple kurtosis

**Phase-Space Persistent Homology**:
The multi-scale topological invariant spectrum (superlevel Betti numbers and birth–death persistence bars) of a three-dimensional ion velocity distribution function, distinguishing single-connected **AC Heating** pitch-angle diffusion bridges from detached multi-component **DC Heating** reconnection beams or cavities.
_Avoid_: Moment anisotropy, Gaussian peak counting

**Wasserstein Kinetic Free-Energy Distance**:
The metric optimal-transport distance (`W_2`) in three-dimensional velocity space between an observed ion velocity distribution and a reference Maxwellian or bi-Maxwellian equilibrium, measuring non-thermal phase-space deformation in units of thermal speed.
_Avoid_: L2 residual, chi-square misfit

**Cyclotron-Resonant Diffusion Shell**:
A curved constant-phase-space-density locus in proton velocity space centered near the outward Alfvén wave phase frame rather than the bulk plasma frame, produced by elastic wave-frame pitch-angle scattering across the **Helicity Barrier**.
_Avoid_: Isotropic halo, parallel beam tail
