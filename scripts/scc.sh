#!/bin/bash
# Mac client. The local Markdown config is data, never shell input.
set -euo pipefail
umask 077
cd "$(dirname "$0")/.."
config=.local/scc-config.md
fail() { echo "$*" >&2; exit 1; }
usage() { fail "Usage: bash scripts/scc.sh {setup BU_LOGIN SGE_PROJECT ABSOLUTE_ROOT | login | check | stage}"; }
valid_root() { [[ $1 =~ ^/[a-zA-Z0-9_./-]+$ && $1 != *..* && $1 != */ ]]; }

action=${1:-check}
if [[ $action == setup ]]; then
    [[ $# == 4 ]] || usage
    [[ $2 =~ ^[a-zA-Z0-9][a-zA-Z0-9._-]*$ && $3 =~ ^[a-zA-Z0-9][a-zA-Z0-9._-]*$ ]] || usage
    valid_root "$4" || usage
    [[ ! -L .local && ! -e $config && ! -L $config ]] || fail "Check .local/ manually. No configuration overwritten."
    git check-ignore -q "$config" || fail "The local config must be ignored by Git."
    mkdir -p .local
    chmod 700 .local
    set -C
    {
        echo '# Private SCC settings for this Mac'
        printf '\n- **SSH host alias**: `%s@scc1.bu.edu`\n' "$2"
        printf -- '- **Remote HPC root (`$CORONAL_ROOT`)**: `%s`\n' "$4"
        printf -- '- **SGE project**: `-P %s`\n' "$3"
        echo '- **Activation**: `source "$CORONAL_ROOT/activate_env.sh"`'
    } > "$config"
    echo "Saved private settings. Run bash scripts/scc.sh login in Terminal."
    exit 0
fi
[[ $# -le 1 ]] || usage
case "$action" in login|check|stage) ;; *) usage ;; esac
[[ ! -L .local && -f $config && ! -L $config ]] || fail "Check private configuration. See docs/SCC_ACCESS.md."
target=$(awk -F'`' '/^[-] \*\*SSH host alias\*\*/ {print $2}' "$config")
root=$(awk -F'`' '/^[-] \*\*Remote HPC root / {print $4}' "$config")
[[ $target =~ ^[a-zA-Z0-9][a-zA-Z0-9_.-]*(@scc1\.bu\.edu)?$ ]] || fail "Invalid SCC target."
valid_root "$root" || fail "Invalid SCC root."

opts=(-S "$HOME/.ssh/cm-%C" -o ForwardAgent=no -o ForwardX11=no -o ClearAllForwardings=yes)
if [[ $action == login ]]; then
    [[ -t 0 && -t 1 ]] || fail "Run login personally in an interactive Terminal."
    mkdir -p "$HOME/.ssh"
    echo "Keep this window open. Use exit when done."
    exec ssh "${opts[@]}" -o ControlMaster=auto -o ControlPersist=no "$target"
fi
ssh "${opts[@]}" -O check "$target" 2>/dev/null ||
    fail "No accessible session on this Mac. Run bash scripts/scc.sh login in Terminal."
# Refuse a new connection if the authenticated master exits.
remote() {
    ssh "${opts[@]}" -T -o BatchMode=yes -o ControlMaster=no -o ProxyCommand=false "$target" \
        "umask 077; cd '$root' && test -O . && test \"\$(stat -c %a .)\" = 2700 || { echo 'Check SCC root and permissions' >&2; exit 1; }; $1"
}

# Name the snapshot by the Git tree so documentation changes reuse it.
rev=$(git rev-parse HEAD)
tree=$(git rev-parse "$rev:scripts")
[[ -z $(git status --porcelain -- scripts) ]] || fail "Local scripts have uncommitted changes. Check a clean revision."
digest=$(git ls-files -z scripts | xargs -0 shasum -a 256 | LC_ALL=C sort | shasum -a 256 | cut -d' ' -f1)

if [[ $action == stage ]]; then
    published=$(GIT_TERMINAL_PROMPT=0 git ls-remote --exit-code origin refs/heads/main | cut -f1)
    [[ $rev == "$published" ]] || fail "Stage only the published main commit."
    [[ -z $(git ls-tree -r "$rev" scripts | grep -v '^100[67]' || true) ]] || fail "Only regular scripts may be staged."
    # Only committed scripts travel. Never point a sync at active scripts, runs or data.
    git archive --format=tar "$rev" scripts | remote "
        set -euo pipefail
        mkdir -p code
        test -O code && test ! -L code || exit 1
        case \$(stat -c %a code) in 700|2700) ;; *) exit 1 ;; esac
        cd code
        if test -e '$tree'; then
            cat >/dev/null
        else
            tmp=\$(mktemp -d .stage.XXXXXXXX)
            tar --no-same-owner --no-same-permissions -xf - -C \"\$tmp\"
            cd \"\$tmp\"
            test \"\$(find scripts -type f -exec sha256sum {} + | LC_ALL=C sort | sha256sum | cut -d' ' -f1)\" = '$digest'
            test -z \"\$(find . -perm /077 -print -quit)\"
            cd ..
            mv -Tn \"\$tmp\" '$tree'
        fi"
fi

remote "bash -s -- '$tree' '$digest'" <<'SCC_CHECK'
set -euo pipefail
umask 077
test -r activate_env.sh && test -x envs/coronal_heating/bin/python || exit 1
envs/coronal_heating/bin/python -B -V
for d in data/pilot data/catalog/E{10..24} runs/{pilot_audit,catalog_g5,catalog_g6,topology_g7}; do
    [[ -d $d && -r $d && -x $d ]] || { echo "Unavailable: $d" >&2; exit 1; }
done
sign=runs/psp_sign_member_20261212_2235/verified
for f in runs/pilot_audit/pilot_closure_model_g3_g4_results.json \
         runs/catalog_g5/gate_g5_frozen_blind_masks.json \
         runs/catalog_g6/gate_g6_population_verdict_and_loeo.json \
         runs/topology_g7/gate_g7_topology_and_roughness_verdict.json \
         "$sign"/common_E{10,11}.npz; do
    [[ -s $f && -r $f ]] || { echo "Unavailable: $f" >&2; exit 1; }
done
echo "OK: private root, pilot and E10-E24 directories, G1-G7 result markers and verified E10/E11 common-axis files."
echo "Current SCC jobs (qstat):"
qstat -u "$USER"
for d in code "code/$1"; do
    [[ -d $d && -O $d && ! -L $d ]] || { echo "Missing or unsafe $d. See docs/SCC_ACCESS.md." >&2; exit 1; }
    case $(stat -c %a "$d") in 700|2700) ;; *) echo "Check permissions of $d" >&2; exit 1 ;; esac
done
cd "code/$1"
[[ -z $(find . \( -perm /077 -o -type l \) -print -quit) ]] || { echo "Check snapshot permissions." >&2; exit 1; }
actual=$(find scripts -type f -exec sha256sum {} + | LC_ALL=C sort | sha256sum | cut -d' ' -f1)
[[ $actual == "$2" ]] || { echo "Script checksum mismatch." >&2; exit 1; }
echo "OK: private script snapshot code/$1 matches this checkout (SHA-256)."
SCC_CHECK
