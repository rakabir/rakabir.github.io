#!/bin/bash
#SBATCH --job-name=pgi_prep
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=3:00:00
#SBATCH --output=logs/prep_scores.out
set -euo pipefail
source "$PROJ/config.sh"; activate; cd "$WORK"
Rscript "$PROJ/06_prep_scores.R"
