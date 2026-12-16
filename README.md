# Solar Coronal Heating Mechanism Investigation

**Resume the project** · [Research status and next decisions](CURRENT_STATUS.md) · [Mac mini setup and routine handoff](docs/NEW_DEVICE_SETUP.md) · [SCC access](docs/SCC_ACCESS.md)

An observational and 1D physical-modeling investigation of **Quiescent Coronal Heating** in the **Open-Field Coronal Hole** **Coronal Regime**, testing a pre-registered, falsifiable two-stage hybrid hypothesis (**DC** supergranulation **Basal Seeding** + **AC** **Helicity Barrier** **Coronal Dissipation**) across `9.86–207 R_☉` via a consecutive, outcome-blind 15-encounter Parker Solar Probe (`E10–E24`, Nov 2021 – Jun 2025) and Solar Orbiter radial-alignment census.

The [proton heating study](docs/adr/0004-distinguish-cyclotron-resonant-and-stochastic-heating.md) asks which features of energy transfer the observations can identify. The [E10/E11 feasibility audit](reports/heating/01-psp-sign-feasibility.md) leaves the sign of the velocity-space flux unresolved.

## Census results and manuscript

- **Comprehensive Synthesis Manuscript**: [Incompressible Alfvénic Helicity-Barrier Dissipation and Non-Stationary Network Basal Seeding in Open-Field Coronal Holes (9.86–207 $R_\odot$)](reports/final/01-open-field-coronal-heating-manuscript.md)
- **Higher-Order Rough Geometry (`D4`) & 3D Phase-Space Topology (`D5`) Census (`Gate G7`)**: [Rough Vector-Field Geometry and 3D Phase-Space Topology Across the Helicity Barrier](reports/topology/01-gate-g7-rough-geometry-and-phase-space-topology.md)
- **Pre-Registered Architecture & Vocabulary**: [ADR-0001](docs/adr/0001-in-situ-open-field-closure-and-two-stage-hypothesis.md) · [ADR-0002](docs/adr/0002-multi-encounter-blind-census-and-hierarchical-verdict.md) · [ADR-0003](docs/adr/0003-rough-field-multifractal-and-phase-space-topology-census.md) · [GLOSSARY.md](GLOSSARY.md)

| Diagnostic / Gate | Multi-Encounter (`E10–E24`) Result (Frozen Blind Masks) | Verdict |
| :--- | :--- | :---: |
| **`Gate G5` Blind Census** | `15/15` encounters (`117.42 GB ≤ 120 GB`, `99.96%` completeness), `36,691` 3D `Core + Beam` VDFs (`93.41%` median conv.), `6.57%–13.47%` density error, `N_ctrl,⊥ = 305 ≥ 200`, `K = 6` alignments, `8` **Corotation Dwells** | **`PASS`** |
| **`C1` Flux-Tube Energy Closure & 1D ODEs** | `K = 4` conserved open-CH streams: $\bar{\eta}_{\mathrm{AC}} = 1.360$ ($P(>0.50)=97.1\%$, $I^2=0.0\%$; 95% CrI `[0.461, 2.194]`; fixed-effects `1.460 ± 0.371`); zero-param `M1` beats adiabatic `M0` ($\sum\Delta\mathrm{BIC}=+20,387.6$) and `+2`-param DC `M2` on **`4/4`** streams ($\sum\Delta\mathrm{BIC}=-15.18$); $\rho\varepsilon \propto r^{-3.56 \pm 0.15}$ down to `9.86 R_☉` | **`Strong M1 / Marginal 95% CrI_low`** |
| **`D1` Pure `P_⊥` Helicity Barrier** | `939` in-barrier vs. `305` control ($\theta_{BV} > 55^\circ$): $\alpha_{\mathrm{tr},\perp} = -3.818$ vs. $-3.443$, REML **$\Delta\alpha_{\mathrm{tr},\perp} = -0.358 \pm 0.050$ ($7.1\sigma, p = 5.87\times 10^{-13}$)**, 1-hr block-perm $p = 0.0002$; $|\sigma_m|_{\max} = 0.891$; $T_{\perp,c}/T_{\parallel,c} = 3.064$; $C_B = 0.0024$ | **`PASS (7.1σ)`** |
| **`D2` Basal Seeding (`8` Dwells)** | Co-local suprathermal seeding positive on **`8/8`** dwells (`SPAN-I` tail $\bar{r}_s = 0.737, Z = +14.18$; `EPI-Lo` $\bar{r}_s = 0.248, p = 0.0011$; SB–tail $\bar{r}_s = 0.491$); stationary `2.5°–6.0°` Morlet GWS survives only on fast constant-$r$ sweeps (`2/8`, $Z_{\mathrm{meta}} = -2.459$) | **`Split (Non-Stationary Seeding)`** |
| **`D3` Stratified Composition** | Autonomous CME quarantine (`E13_POLPOS`: $\mathrm{O^{7+}/O^{6+}} = 1.292, \mathrm{FIP} = 5.362$); open-CH `SWA-HIS` low-FIP `0.93–1.14` (`med 1.09`), equatorial boundary $\mathrm{O^{7+}/O^{6+}} = 0.103\text{–}0.117$ (`+0.003–0.017` above `0.100`); full $A_{\mathrm{He}}$ proxy `75.0%` | **`Boundary Offset`** |
| **`Gate G6` Verdict & `15`-Fold LOEO** | **`Q3_Mixed_or_Partial_Regime_Support`** — **strictly invariant across `15/15` (`100%`) Leave-One-Encounter-Out folds** | **`15/15 INVARIANT`** |
| **`D4` Rough-to-Smooth Multifractal (`Gate G7`)** | Inertial **Spontaneous Stochasticity** $h_{\mathrm{MHD}}^{(2)} = 0.285 \le 1/3$ (`81.6% ≤ 0.35`); transition $h_{\mathrm{tr},\perp}^{(2)} = 1.059 > 1$ vs. `0.927` (`raw +0.132`, `db3 +0.225`; REML **`+0.070 ± 0.015`, $4.7\sigma, p = 1.2\times 10^{-6}$**; `O(1)` saturates at `0.745`); multifractal collapse $|c_2|: 0.054 \to 0.000$ (**$p = 1.5\times 10^{-39}$**) | **`4.7σ / 10⁻³⁹ Collapse (Marginal REML +0.070 vs +0.10)`** |
| **`D5` 3D VDF Topology & $W_2$ (`Gate G7`)** | `35,986` PSP + `5,851` $\mathrm{He^{2+}}$-excised SolO 3D VDFs (`118.42 GB ≤ 120 GB`): wave-frame $\Delta\mathcal{A}_{\mathrm{res}} = +0.119 \pm 0.009$ (**$13.0\sigma$**), Poisson-null excess $p < 10^{-300}$, single-connected bridging $\Delta\widetilde{W}_2^{\mathrm{Max}} = -0.248$ (**$26.0\sigma$**) vs. HCS tearing ($p = 2.1\times 10^{-9}$), **`4/4` radial relaxation** (`15/15` `LOEO` invariant) | **`PASS (13.0σ / 4 of 4 Streams)`** |

## Repository Layout

```text
.
├── AGENTS.md                       # Workspace storage, compute, and privacy policy
├── CURRENT_STATUS.md               # Decisions, evidence, open questions and handoff
├── GLOSSARY.md                     # Canonical domain terminology
├── docs/
│   ├── adr/                        # Scope, census and proton heating decisions (ADR-0001..0004)
│   ├── proton-heating-*.md         # Derivations, observability and proposed two-point bound
│   └── agents/                     # GitHub issue-tracker, triage-label, and domain-doc specs
├── reports/
│   ├── heating/                    # E10/E11 exploratory feasibility audit
│   ├── final/                      # Publication-grade comprehensive synthesis manuscript (01-open-field-coronal-heating-manuscript.md)
│   ├── topology/                   # Gate G7 rough-geometry (D4) & 3D VDF topology (D5) report, manifests & 4 figures
│   ├── catalog/                    # E10–E24 Gate G5/G6 audit reports, frozen blind masks, JSON outputs & 5 figures
│   ├── pilot/                      # E10/E11 Gate G1–G4 calibration & benchmark verification reports, JSON outputs & 4 figures
│   └── research/                   # Cited primary-source landscape surveys (open-field CH, AR loops, quiet Sun)
├── scripts/
│   ├── scc.sh                      # Mac client for SCC access and versioned script snapshots
│   ├── heating/                    # Proton sampling, sign, alignment and analytical checks
│   ├── pilot/                      # Pilot ingestion, calibration, PFSS, and closure/ODE scripts + SGE qsub wrappers
│   ├── catalog/                    # E10–E24 tiered ingestion, array calibration, blind mask freeze, ODE array & LOEO scripts
│   └── topology/                   # Gate G7 Wavelet-Leader multifractal, 3D cubical PH / Wasserstein & SWA-PAS VDF scripts
└── .agents/skills/                 # Installed mattpocock/skills workflow suite
```

## Storage & Compute Policy

This repository intentionally stores **only** reports, domain documentation, lightweight analysis scripts, figures, and compact JSON manifests—never raw or processed FITS/CDF/HDF5 datasets.

Heavy datasets (`118.42 GB` tiered remote archive across `E10–E24` including `SOLO_L2_SWA-PAS-VDF`, strictly `≤ 120.0 GB`), conda environments, and SGE batch runs live exclusively on remote HPC storage pointed to by `$CORONAL_ROOT` (with strict owner-only `umask 077` / `chmod go-rwx` permissions). Local machine/cluster paths are kept outside version control in `.local/scc-config.md`.

### Reproduction only

The following commands submit jobs or write outputs. For a device switch, use the [read-only SCC check](docs/SCC_ACCESS.md). Before a new run, verify the active script paths, allocation, output locations and existing results with the owner.

```bash
# On SCC after setting CORONAL_ROOT for an approved run
umask 077
source "$CORONAL_ROOT/activate_env.sh"

# Pilot pipeline (Gates G1–G4):
python3 scripts/pilot/01_ingest_pilot_data.py
qsub -V scripts/pilot/run_gate_g2_qsub.sh
qsub -V scripts/pilot/run_pilot_g3_g4_qsub.sh

# Consecutive 15-encounter blind census (Gates G5–G6):
qsub -V scripts/catalog/run_catalog_ingest_qsub.sh
qsub -V -t 1-15 scripts/catalog/run_catalog_g5_array.sh
qsub -V scripts/catalog/run_catalog_g5_freeze_qsub.sh
qsub -V -t 1-15 scripts/catalog/run_catalog_g6_array.sh
qsub -V scripts/catalog/run_catalog_g6_verdict_qsub.sh

# Higher-order rough geometry & 3D VDF phase-space topology (Gate G7):
python3 scripts/topology/test_synthetic_benchmarks.py
python3 scripts/topology/02_ingest_solo_pas_vdf_aligned.py
qsub -V -t 1-15 scripts/topology/run_d4_array_qsub.sh
qsub -V -t 1-15 scripts/topology/run_d5_array_qsub.sh
qsub -V scripts/topology/run_g7_verdict_qsub.sh
```

## Workflow & Tracking

This investigation is organized with the [Wayfinder](.agents/skills/wayfinder/SKILL.md) cartography workflow tracked natively in **GitHub Issues** (`wayfinder:map`, sub-issues, and native blocking dependencies):

- **Shared Wayfinder Map**: [Solar Coronal Heating Mechanism Investigation](https://github.com/WenxuanLi492/Solar_Coronal_Heating/issues/1)
