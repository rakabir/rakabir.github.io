#!/bin/bash
#SBATCH --job-name=pgi_analysis
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=1:00:00
#SBATCH --output=logs/analysis.out
set -euo pipefail
source "$PROJ/config.sh"; activate; cd "$WORK"
Rscript "$PROJ/10_analysis.R"
