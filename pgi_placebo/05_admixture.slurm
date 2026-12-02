#!/bin/bash
#SBATCH --job-name=pgi_admix
#SBATCH --array=2-8
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --output=logs/admixture_K%a.out
# One K per array task. If short on time, resubmit with --array=2-6.
set -euo pipefail
source "$PROJ/config.sh"; activate
K=$SLURM_ARRAY_TASK_ID
cd "$WORK/struct/admixture"
admixture --cv=5 -s $SEED -j$SLURM_CPUS_PER_TASK ../admix_input.bed $K > K$K.log 2>&1
grep -h "CV error" K$K.log
