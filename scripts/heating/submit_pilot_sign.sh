#!/bin/bash -l
#$ -N psp_sign
#$ -j y
#$ -l h_rt=01:00:00
#$ -t 1-2
#$ -cwd
#$ -o /dev/null
set -eo pipefail
umask 077
: "${CORONAL_ROOT:?Load the project environment and pass -v CORONAL_ROOT,SIGN_RUN to qsub}"
: "${SIGN_RUN:?Set SIGN_RUN to the private run directory before qsub}"
[[ "$SIGN_RUN" == "$CORONAL_ROOT"/runs/* && -d "$SIGN_RUN" && -O "$SIGN_RUN" ]]
cd -- "$SIGN_RUN"
[[ "$(pwd -P)" == "$SIGN_RUN" && -z "$(find . -maxdepth 0 -perm /077 -print)" ]]
exec >>"pilot.${JOB_ID}.${SGE_TASK_ID}.log" 2>&1
source "${CORONAL_ROOT}/activate_env.sh"
cd -- "$SIGN_RUN"
set -u
umask 077
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
case "${SGE_TASK_ID}" in
    1) encounter=E10 ;;
    2) encounter=E11 ;;
    *) exit 2 ;;
esac
case "${1:-sampling}" in
    sampling) python -B -u psp_sign_support.py "$encounter" ;;
    waves) python -B -u psp_sign_waves.py "$encounter" ;;
    joint) python -B -u psp_sign_joint.py "$encounter" ;;
    sensitivity) python -B -u psp_sign_sensitivity.py "$encounter" ;;
    common) python -B -u psp_sign_sensitivity.py "$encounter" --common-axis ;;
    *) exit 2 ;;
esac
echo "Completed ${1:-sampling} $encounter"
