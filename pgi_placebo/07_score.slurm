#!/bin/bash
#SBATCH --job-name=pgi_score
#SBATCH --array=1-21
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=2:00:00
#SBATCH --output=logs/score_%a.out
# One task per line of scores/jobs.tsv: task 1 = both real scores, then 10 batches of
# 50 placebos per trait. Output: scores/<name>.sscore with <SCORE>_SUM columns.
set -euo pipefail
source "$PROJ/config.sh"; activate; cd "$WORK"
read -r name file ncol < <(awk -F'\t' -v n=$((SLURM_ARRAY_TASK_ID + 1)) 'NR==n{print $1, $2, $3}' scores/jobs.tsv) || true
[ -n "${name:-}" ] || { echo "no job line for task $SLURM_ARRAY_TASK_ID"; exit 0; }
plink2 --threads $SLURM_CPUS_PER_TASK --memory 14000 --pfile qc/all \
  --score "$file" 1 2 header-read cols=+scoresums \
  --score-col-nums 3-$ncol \
  --out scores/$name
log "$name done"
