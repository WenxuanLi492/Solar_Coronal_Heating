#!/bin/bash -l
#$ -N cat_g7_d5
#$ -pe omp 8
#$ -l mem_per_core=4G
#$ -l h_rt=01:30:00
#$ -j y
#$ -V

set -euo pipefail
umask 077

: "${CORONAL_ROOT:?Set CORONAL_ROOT before submitting (source activate_env.sh && qsub -V -t 1-15 ...)}"
source "${CORONAL_ROOT}/activate_env.sh"
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

echo "=== Starting Gate G7 D5 Phase-Space TDA Array Task ${SGE_TASK_ID} on $(hostname) at $(date -u) ==="
python3 "${CORONAL_ROOT}/scripts/topology/03_run_d5_phase_space_tda_array.py" --task-id "${SGE_TASK_ID}" --workers 8

chmod go-rwx "${CORONAL_ROOT}/runs/topology_g7"/*"E$((9 + SGE_TASK_ID))"* 2>/dev/null || true
echo "=== Completed Gate G7 D5 Phase-Space TDA Array Task ${SGE_TASK_ID} at $(date -u) ==="
