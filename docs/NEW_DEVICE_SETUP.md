# Mac mini and MacBook handoff

Both Macs use the same GitHub repository and private SCC workspace. Keep one active writer at a time. Google Drive can hold the onboarding note or selected document copies. Keep the working clone outside Drive and iCloud.

## First use

Use Git, GitHub CLI (`gh`), OpenSSH and Bash. Run `gh auth status` and verify the intended account. If needed, sign in personally with `gh auth login --web` and run `gh auth setup-git` for Git over HTTPS. Before the first commit, check the author and use the account's GitHub noreply email.

For a first checkout on the Mac mini, group the project with other open space physics problems. Run these commands in Terminal.

```bash
mkdir -p "$HOME/Projects/Open_Problem_Space_Physics"
git clone https://github.com/WenxuanLi492/Solar_Coronal_Heating.git "$HOME/Projects/Open_Problem_Space_Physics/Solar_Coronal_Heating"
cd "$HOME/Projects/Open_Problem_Space_Physics/Solar_Coronal_Heating"
```

If a checkout already exists, open its root in Codex and follow the resume steps below. Keep the current folder name on any existing Mac. If the URL predates the rename, confirm the owner and repository identity before changing it with `git remote set-url origin https://github.com/WenxuanLi492/Solar_Coronal_Heating.git`.

Configure [SCC access](SCC_ACCESS.md) separately on this Mac. No local science environment or dataset transfer is needed for a handoff. The private Drive folder named `Solar_Coronal_Heating` contains the optional `Mac_mini_start.txt` note. You can also obtain the non-secret connection settings privately from the other Mac.

## Resume on either Mac

1. Inspect the checkout first.

   ```bash
   git remote -v
   git status --short --branch
   git branch -vv
   git fetch origin
   git rev-list --left-right --count HEAD...origin/main
   ```

   On clean `main` tracking `origin/main`, a left count of zero means there are no local-only commits. Run `git pull --ff-only origin main`, then compare `git rev-parse HEAD` with `git rev-parse origin/main`. If the branch differs, local changes exist or commits have diverged, preserve them and reconcile with the previous device first. Do not reset, force-push, auto-stash or silently switch branches.

2. Read [AGENTS.md](../AGENTS.md), [CURRENT_STATUS.md](../CURRENT_STATUS.md), [README.md](../README.md) and the linked reports and decisions. Git transfers committed project context. Record important chat conclusions explicitly.

   ```bash
   gh issue list --state open
   gh issue view 1 --json title,state,body,comments
   gh issue view 13 --json title,state,body,comments
   bash scripts/scc.sh check
   ```

3. Report the branch and commit, current findings, limits, outstanding decisions and SCC job state. If SSH access is pending, continue the document review and label the remote state unverified. Leave new experiments and job submissions for a separate instruction.

## Finish a stage before changing Macs

- Update code, reviewed report figures or summaries and decision records. Update the date, branch, issue links, run locations relative to `$CORONAL_ROOT`, checked results, uncertainties and next question in [CURRENT_STATUS.md](../CURRENT_STATUS.md).
- Run the relevant tests. Review `git status --short`, stage only named files, then inspect `git diff --cached --stat`, `git diff --cached --check` and the actual staged content. Check figures and manifests for private metadata. This repository is public.
- Commit the intended work. On the shared branch run `git push origin main`. Compare `git rev-parse HEAD` with the SHA from `git ls-remote origin refs/heads/main`. If push fails, preserve the commit and describe the pending work. Record a separate working branch explicitly if one was requested.
- For a new published script tree, run `bash scripts/scc.sh stage`. It verifies the new snapshot. Otherwise run `bash scripts/scc.sh check`. Confirm a clean worktree and report the SHA, checks and any remaining limitations. Keep any unfinished upload or running job visible to the next device.

## Prompt for Codex

> 请接手 https://github.com/WenxuanLi492/Solar_Coronal_Heating 。如果是 Mac mini 首次克隆，请放到 `~/Projects/Open_Problem_Space_Physics/Solar_Coronal_Heating`。已有副本就从原目录继续。按 AGENTS.md 和 docs/NEW_DEVICE_SETUP.md 安全同步并确认分支，读交接文档、相关研究记录和 GitHub Issues，检查 SCC 已有数据、结果、脚本版本和队列。用中文汇报已完成的工作、证据局限和下一步待定问题。只做交接，不提交作业，不启动新实验。需要登录时由我本人操作。
