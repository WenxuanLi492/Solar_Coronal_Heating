# Solar Coronal Heating Investigation

Workspace for investigating the solar coronal heating mechanism using the Wayfinder workflow (`mattpocock/skills`).

## MacBook and Mac mini handoff

Use one writing device at a time. The shared branch is `main`. Keep local discussions that affect the work discoverable in the repository.

- **Resume** — Check the remote, branch and working tree. Fetch, then use `git pull --ff-only origin main` only on clean, matching `main` with no unpublished commits. Preserve uncommitted work or divergent branches. Re-read this file after pulling. Follow [new device setup](docs/NEW_DEVICE_SETUP.md) on a fresh Mac.
- **Read before acting** — Start with [current status](CURRENT_STATUS.md), README, the relevant ADRs, the [research map](https://github.com/WenxuanLi492/Solar_Coronal_Heating/issues/1) and related Issues and comments. Run `bash scripts/scc.sh check` per [SCC access](docs/SCC_ACCESS.md). Report any unverified state. A handoff never starts a new experiment or resolves an open scientific decision.
- **Finish a stage** — Update the affected scripts and compact reports, record decisions and rationale in the relevant docs, then refresh `CURRENT_STATUS.md` with evidence, limitations, branch, relative SCC locations, open questions and the next action. Preserve rejected or paused options. Keep private details out of the public record.
- **Publish the handoff** — Unless the user asked for read-only or local work, test and review the exact diff, commit only intended public files, push the agreed branch without force and verify the remote SHA. On published `main`, use `bash scripts/scc.sh stage` for changed scripts and `bash scripts/scc.sh check` to verify. Report any pending step explicitly. Google Drive is optional for onboarding or document copies. Never sync a checkout, credentials or datasets through it.

## Storage & Compute Policy (Mandatory)

- **Local repository**: Keep lightweight! Store **only** reports, literature notes (`reports/`), domain documentation (`GLOSSARY.md`, `docs/`), and small analysis scripts/configs (`scripts/`). **Do NOT download, store, or commit raw/processed datasets, simulation outputs, large FITS/CDF/HDF5/NetCDF files, or heavy intermediate artifacts locally.**
- **Remote data & compute (HPC / BU SCC)**: Store all datasets, simulation outputs, caches, conda environments, and heavy compute artifacts remotely under `$CORONAL_ROOT` (see gitignored local config `.local/scc-config.md` for SSH host alias, cluster path, activation script, and SGE project details).
- **Privacy requirement**: Remote storage under `$CORONAL_ROOT` is strictly owner-only (`drwx--S---`, `user::rwx`, `group::---`, `other::---`). Preserve owner-only permissions (`chmod go-rwx` / `umask 077`) on all newly created files and subdirectories, and never commit personal usernames, cluster home paths, or credentials to this public repository.

## Agent skills

Full `mattpocock/skills` suite (`engineering`, `productivity`, and `misc` — 31 skills) installed under `.agents/skills/`.

### Issue tracker

GitHub Issues on `WenxuanLi492/Solar_Coronal_Heating` (via `gh` CLI). See `docs/agents/issue-tracker.md`.

### Triage labels

Default canonical triage role labels (`needs-triage`, `needs-info`, `ready-for-agent`, `ready-for-human`, `wontfix`). See `docs/agents/triage-labels.md`.

### Domain docs

Single-context layout (`GLOSSARY.md` and `docs/adr/` at repo root). See `docs/agents/domain.md`.
