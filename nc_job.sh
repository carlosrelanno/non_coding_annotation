#!/bin/bash
#$ -cwd
# Job wrapper used by run_noncoding.sh: runs one step and, only if it succeeds, writes its
# signature (that is how run_noncoding.sh knows the step is done and up to date).
#   nc_job.sh <signature file> <signature> <command> [args...]
set -euo pipefail
sig_file=$1; sig=$2; shift 2
# shellcheck disable=SC1090
source "$CONF"
source "$CONDA_SH"
conda activate "$CONDA_ENV"
echo "[$(date)] $(hostname): $*"
rm -f "$sig_file"
"$@"
echo "$sig" > "$sig_file"
rm -f "$sig_file.jobid"
echo "[$(date)] done"
