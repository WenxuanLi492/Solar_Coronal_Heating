# Distinguish ion cyclotron resonant heating from stochastic heating

On 2026-12-12 we selected the next research question for the [open-field investigation](./0001-in-situ-open-field-closure-and-two-stage-hypothesis.md). Under what conditions can observations of near-Sun protons distinguish [Ion Cyclotron Resonant Heating](../../GLOSSARY.md#heating-mechanisms) from [Stochastic Heating](../../GLOSSARY.md#heating-mechanisms)? The existing wave energy budget and magnetic spectra alone cannot identify which ions absorb energy or how they gain it.

## Scope

This decision concerns proton energization during Coronal Dissipation. It leaves the origin of the injected energy open and preserves the [E10–E24 census](./0002-multi-encounter-blind-census-and-hierarchical-verdict.md) and its original criteria. A helicity barrier signature alone does not establish either heating channel. [Johnston et al. (2025)](https://doi.org/10.1103/rp85-hhg4) model the two processes as limits of a continuum, so evidence for both or insufficient separation must remain possible.

## Primary discriminant

On 2026-12-12 we selected the [Velocity-Space Heating Distribution](../../GLOSSARY.md#validation-concepts) as the primary discriminant. Compare where protons gain or lose perpendicular energy and by how much over the same interval.

Use the signed two-dimensional $H_\perp(u,w)$ as the primary target, with $u=v_\parallel$ along the local mean magnetic field and $w=v_\perp\geq 0$. Retaining signed $u$ lets us test whether transfer follows the resonant velocities predicted from the waves. Keep the one-dimensional projection $h_\perp(w)=\int H_\perp(u,w)\,du$ for comparison with published profiles under a common energy convention, normalization and coverage. The peak speeds in [Ervin et al. (2026)](https://doi.org/10.1103/s4q4-v7rm) are specific to their event.

## Identifiability first

On 2026-12-12 we decided to establish [Identifiability](../../GLOSSARY.md#validation-concepts) before choosing a reconstruction method. Ask which features of $H_\perp$ all solutions consistent with the same observations must share. Separate what follows from particle conservation from what requires a transport model, boundary information or a specific scattering law. A unique prediction of a fitted model can still depend on assumptions the measurements cannot test.

Keep the two-dimensional target and its one-dimensional projection. For each proposed discriminant, state its observational requirements and what a failure would exclude. The [identifiability analysis](../proton-heating-identifiability.md) develops candidate tests.

## Three limiting cases

On 2026-12-12 we agreed to compare all three idealized diffusion models in the same physical frame.

1. Pure perpendicular diffusion preserves $u$.
2. Diffusion along dispersive ion cyclotron resonant surfaces uses the signed phase speed $V_{\rm IC}(u)$ of a specified resonant branch.
3. Diffusion along constant-energy surfaces in the outward Alfvén frame uses the signed outward Alfvén velocity $V_{\rm out}$, independent of particle velocity at a given location.

The third case matters because [Ervin et al. (2026, preprint), footnote 1](https://arxiv.org/html/2610.24296v1) describe conditions under which stochastic heating could produce a similar geometry to resonant scattering. These are limiting motions for testing the original two mechanisms. The result may support several cases or exclude them all. Shape agreement alone does not establish energy transfer or a microscopic cause.

## First observational discriminant

On 2026-12-12 we selected the sign of the net proton flux across a parallel velocity plane, or a weighted band of such planes, as the first observational discriminant. The [three-model comparison](../proton-heating-model-comparison.md#3-from-a-local-prediction-to-a-quantity-constrained-by-conservation) defines $\mathcal J_a$ in velocity space with the positive direction oriented outward along the field. This differs from the radial solar-wind particle flux.

Where the directional gradients and supported wave branches satisfy the stated ordering, pure perpendicular diffusion predicts zero, dispersive resonant diffusion predicts a negative sign, and diffusion in the outward Alfvén frame predicts a positive sign. Strict signs require active diffusion and control of competing contributions across the perpendicular range. A predicted sign from a fitted distribution is distinct from an observed crossing rate. Measurements consistent with zero can leave the sign unresolved.

The [single-trajectory counterexample](../proton-heating-observability.md#even-the-sign-can-be-ambiguous) explains why even complete distributions and moment constraints do not fix this sign under conservation alone. The [E10 and E11 feasibility audit](../../reports/heating/01-psp-sign-feasibility.md) assesses coverage and tests the sensitivity of the predicted band. It leaves the sign unresolved.

## Open decisions

The [two-point upper bound](../proton-heating-two-point-bound.md) is a proposed follow-up. It concerns transport integrated along an expanding flux tube. Adopting that test or a set of spacecraft windows remains open.

The [physical derivation](../proton-heating-in-velocity-space.md) defines the flux convention. The [inversion analysis](../proton-heating-inversion.md) explains what extra information a full map requires. The dispersion prescription, wave selection, diffusion amplitudes, event selection, transport estimator and decision thresholds remain open.
