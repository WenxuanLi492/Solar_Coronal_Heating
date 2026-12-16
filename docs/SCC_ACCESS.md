# Private SCC access from either Mac

Each Mac authenticates independently. GitHub holds the public code and research record. BU SCC holds all observations, intermediate files, environments, logs and full results under the existing owner-only `$CORONAL_ROOT`.

## Set up once on a new Mac

From the repository root, use the owner's BU login, SGE project and existing absolute remote project root. Obtain the latter two privately from the other Mac or the owner's Drive note. The arguments below are variables to set on the Mac. Never enter a password or Duo code as an argument.

```bash
bash scripts/scc.sh setup "$BU_LOGIN" "$SGE_PROJECT" "$CORONAL_ROOT"
```

This writes a gitignored `.local/scc-config.md` with mode 600 in a private directory. It refuses to replace an existing file. The target is the BU login at `scc1.bu.edu`. An existing configuration can instead name a local SSH alias. No changes to SSH configuration are necessary. Keep these settings and all account information out of Issues and commits.

## Start a session

1. The owner runs `bash scripts/scc.sh login` in a Mac Terminal from this checkout. Verify any new host key using a trusted BU source, complete authentication and Duo in Terminal, and leave the session open.
2. In a second terminal or Codex on the **same Mac and macOS account**, run `bash scripts/scc.sh check`. This reuses the authenticated socket. It cannot initiate a fresh login. When finished, type `exit` in the original Terminal.
3. If the socket is unavailable, check the account, host, Terminal session and local permission to access SSH. A previous login on a different Mac does not carry over. If a path or permission check fails, verify the private settings before changing any files. Do not recreate the project or redownload data.

The read-only check requires clean tracked scripts. It checks root ownership and mode 2700, the environment's Python executable, pilot and E10–E24 directories, selected G1–G7 and verified proton results, the owner's queue and the script snapshot. It does not validate every observation or rerun a pipeline. The login shell can print an `intel/2018` dependency warning. Check command exit status and Python separately. The existing environment passed the analytical tests despite that warning at handoff.

## Script snapshots and runs

After publishing changed scripts on `main`, run `bash scripts/scc.sh stage` on one Mac. It checks the live GitHub SHA and sends only the committed `scripts/` tree over SSH. On SCC it creates a private snapshot under `$CORONAL_ROOT/code/<scripts-tree>/scripts/` and verifies file contents by SHA-256. Obtain the tree ID with `git rev-parse HEAD:scripts`. Repeating the command verifies the existing copy. A mismatch needs investigation. Never overwrite an older snapshot.

On a device switch, use `check` alone. A missing snapshot means staging is pending. The snapshot is separate from the original `$CORONAL_ROOT/scripts/` used by the pilot, catalogue and G7 job wrappers. Some historical pilot wrappers contain machine-specific settings. Both the published scripts and the archived run provenance are retained. Verify the source actually invoked by a wrapper before any approved run.

For approved compute work only, set `CORONAL_ROOT` from the private config **on SCC**, run `umask 077`, then `source "$CORONAL_ROOT/activate_env.sh"` and `umask 077` again. Use the private SGE allocation, keep job logs and outputs below the private root, choose fresh run directories and preserve owner-only permissions. See [current status](../CURRENT_STATUS.md) for the verified run locations. The [proton audit](../reports/heating/01-psp-sign-feasibility.md#5-reproduction-on-scc) has separate staging instructions for that pipeline.
