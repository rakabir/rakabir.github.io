#!/bin/bash
# Submit the whole compute pipeline with dependencies, AFTER 01_download.sh has finished.
#   bash ~/pgi_placebo/submit_all.sh            # everything
#   FAST=1 bash ~/pgi_placebo/submit_all.sh     # fallbacks: ADMIXTURE K=2-6, 5 GATK samples
# Optional: PARTITION=main bash submit_all.sh
set -euo pipefail
source "$(dirname "$0")/config.sh"
cd "$PROJ"; mkdir -p logs
export PROJ WORK
P=""; [ -n "${PARTITION:-}" ] && P="-p $PARTITION"
sb() { sbatch --parsable $P --export=ALL "$@"; }

ADMIX_ARRAY=2-8; HC_ARRAY=1-10
if [ "${FAST:-0}" = 1 ]; then ADMIX_ARRAY=2-6; HC_ARRAY=1,3,5,7,9; fi
NJOBS=$(( 2 * (N_PLACEBO + PLACEBO_BATCH - 1) / PLACEBO_BATCH + 1 ))

j2=$(sb 02_convert.slurm)
j3=$(sb --dependency=afterok:$j2 03_merge_qc.slurm)
j4=$(sb --dependency=afterok:$j3 04_structure.slurm)
j5=$(sb --dependency=afterok:$j4 --array=$ADMIX_ARRAY 05_admixture.slurm)
j6=$(sb --dependency=afterok:$j3 06_prep_scores.slurm)
j7=$(sb --dependency=afterok:$j6 --array=1-$NJOBS 07_score.slurm)
if [ "${SKIP_GATK:-0}" = 1 ]; then j8=skipped; j9=skipped   # GATK already submitted separately
else
j8=$(sb --array=$HC_ARRAY 08_gatk_call.slurm)           # independent of everything else
j9=$(sb --dependency=afterok:$j8 09_gatk_joint.slurm)
fi
j10=$(sb --dependency=afterok:$j4:$j7 10_analysis.slurm) # rerun by hand after ADMIXTURE / GATK finish

cat <<EOF
Submitted:
  convert      $j2   (array 1-23)
  merge+QC     $j3
  structure    $j4
  admixture    $j5   (K=$ADMIX_ARRAY)
  prep scores  $j6
  scoring      $j7   (array 1-$NJOBS)
  GATK HC      $j8   (array $HC_ARRAY)
  GATK joint   $j9
  analysis     $j10
Watch:  squeue -u \$USER     Logs: $PROJ/logs/
EOF
