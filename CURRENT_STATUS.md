# Solar Coronal Heating | Research handoff

Updated 2026-12-17 · Shared branch `main` · Last scientific update 2026-12-12

For a new Mac mini checkout, use the [setup commands](docs/NEW_DEVICE_SETUP.md#first-use) under `Open_Problem_Space_Physics`. Existing checkouts and SCC paths stay unchanged.

**The current question is whether the observations can distinguish ion cyclotron resonant heating from stochastic heating.** The E10–E24 survey found mixed support for the two-stage hypothesis. The E10/E11 follow-up leaves the direction of proton transport in velocity space unresolved. The next step is a research decision.

## Where to resume

1. Read [ADR-0004](docs/adr/0004-distinguish-cyclotron-resonant-and-stochastic-heating.md) and the [E10/E11 audit](reports/heating/01-psp-sign-feasibility.md). Discuss whether a [two-point upper bound](docs/proton-heating-two-point-bound.md) is worth testing on the 18 candidate E11 windows. No spacecraft windows, estimator, dispersion model or decision threshold have been approved for this test.
2. Separately, [#13, publication package](https://github.com/WenxuanLi492/Solar_Coronal_Heating/issues/13), is open. The [draft manuscript](reports/final/01-open-field-coronal-heating-manuscript.md) includes G7 in §7.2. Check figures, systematic uncertainties, references and reproducibility against the issue before closing it. The current draft is in `reports/final/`.
3. The [Wayfinder map, #1](https://github.com/WenxuanLi492/Solar_Coronal_Heating/issues/1), and #13 were the two open issues at handoff. Issues #2–12 are closed. The later G7 and proton work is recorded in the repository. Refresh issues and comments on each switch.

## Evidence and decisions to preserve

| Stage | What the study found | Constraint on interpretation |
| --- | --- | --- |
| [G1–G4 pilot](reports/pilot/02-pilot-closure-and-benchmark-verification.md) | Pilot verification passed on E10 and E11. [ADR-0001](docs/adr/0001-in-situ-open-field-closure-and-two-stage-hypothesis.md) targets quiescent open-field coronal holes. | E10 and E11 have already informed the study. They cannot serve as fresh holdouts. |
| [G5 selection](reports/catalog/01-gate-g5-catalog-manifest-and-blind-masks.md) and [G6 verdict](reports/catalog/02-multi-encounter-closure-and-hierarchical-verdict.md) | All 15 leave-one-encounter-out folds retain `Q3_Mixed_or_Partial_Regime_Support`. M1 wins on four conserved streams and D1 passes. The lower C1 interval limit is 0.461 against 0.50, D2 splits and D3 exceeds the oxygen cutoff. | Keep the [census criteria](docs/adr/0002-multi-encounter-blind-census-and-hierarchical-verdict.md) and [blind masks](reports/catalog/gate_g5_frozen_blind_masks.json) fixed. |
| [G7 field geometry and velocity distributions](reports/topology/01-gate-g7-rough-geometry-and-phase-space-topology.md) | D4 misses its effect-size target (+0.070 vs +0.100). D5 passes (+0.119 ± 0.009) with relaxation in 4/4 streams. | [ADR-0003](docs/adr/0003-rough-field-multifractal-and-phase-space-topology-census.md) tests geometry. Similar shapes can arise from different microscopic processes. |
| [Proton heating](reports/heating/01-psp-sign-feasibility.md) | 35,698 eligible scans. E10 and E11 yield 1,943 and 5,178 nominal matches. Only 0 and 6 respectively pass both cell checks. None of those six also meet the four-count criterion. | These are correlated scans. No crossing sign was measured and no heating mechanism was excluded. |

**Agreed approach.** Establish [identifiability](docs/proton-heating-identifiability.md) before [inversion](docs/proton-heating-inversion.md). Keep the [signed two-dimensional heating distribution and its one-dimensional projection](docs/proton-heating-in-velocity-space.md). First test transport across a parallel **velocity** plane. [Three ideal models](docs/proton-heating-model-comparison.md) predict zero, negative or positive crossings under specific assumptions. A [single trajectory](docs/proton-heating-observability.md) can yield identical observations with opposite signs.

**Open proposal.** Looser timing permits 628 E11 scans in 18 ten-minute PSP bins. Common parcel identity and steady transport remain unverified. A robustly negative upper bound might exclude zero for the integrated segment if mapping, potential, coverage, storage and source uncertainties can be bounded. A positive upper bound cannot establish positive flux. E10 offers a separate density check. Preserve the possibility that the available evidence cannot distinguish the models.

## Where to find the evidence on SCC

All locations are relative to the private `$CORONAL_ROOT`. See [SCC access](docs/SCC_ACCESS.md) for a read-only check.

| Scope | Location |
| --- | --- |
| Pilot and catalogue | `data/pilot/`, `data/catalog/E10` through `E24` |
| Pilot through G7 | `runs/pilot_audit/`, `runs/catalog_g5/`, `runs/catalog_g6/`, `runs/topology_g7/` |
| E10/E11 audit | `runs/psp_sign_member_20261212_2235/verified/` · use `common_E10` and `common_E11` with `center_18_guard` and `both_18_guard`. Earlier mixed-axis runs are historical. |
| Environment and code | `activate_env.sh`, `envs/coronal_heating/`, versioned `code/<scripts-tree>/scripts/` and the original runtime `scripts/` |

On 2026-12-16 the ten pilot, catalogue and topology JSON reports matched their SCC counterparts after replacing private paths in two G2 files. The nine heating files matched the verified run. The two analytical test suites passed 10 tests. No jobs appeared in the owner's queue at inspection. These checks did not repeat the scientific analyses. Use [the device handoff procedure](docs/NEW_DEVICE_SETUP.md) to refresh the state.
