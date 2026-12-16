#!/bin/bash -l
#$ -N cat_g7_synth
#$ -pe omp 4
#$ -l mem_per_core=4G
#$ -l h_rt=00:45:00
#$ -j y
#$ -V

set -euo pipefail
umask 077

: "${CORONAL_ROOT:?Set CORONAL_ROOT before submitting}"
source "${CORONAL_ROOT}/activate_env.sh"

echo "=== Starting Gate G7 Population Synthesis & Figures on $(hostname) at $(date -u) ==="
python3 "${CORONAL_ROOT}/scripts/topology/04_synthesize_g7_verdict_and_figures.py"
chmod go-rwx "${CORONAL_ROOT}/runs/topology_g7"/* 2>/dev/null || true
echo "=== Completed Gate G7 Population Synthesis & Figures at $(date -u) ==="
