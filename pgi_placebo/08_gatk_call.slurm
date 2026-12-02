#!/bin/bash
#SBATCH --job-name=pgi_hc
#SBATCH --array=1-10
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=8:00:00
#SBATCH --output=logs/hc_%a.out
# HaplotypeCaller in GVCF mode on chr22, one sample per task.
# If short on time: --array=1,3,5,7,9 (one sample per continental group).
set -euo pipefail
source "$PROJ/config.sh"; activate; cd "$WORK"
read -r s pop sp url < <(sed -n "${SLURM_ARRAY_TASK_ID}p" meta/gatk_samples.tsv)
[ -s cram/$s.chr22.bam.bai ] || { echo "missing cram/$s.chr22.bam; rerun 01_download.sh"; exit 1; }
gatk --java-options "-Xmx12g" HaplotypeCaller \
  -R "$REF" -I cram/$s.chr22.bam -L chr22 -ERC GVCF \
  --native-pair-hmm-threads $SLURM_CPUS_PER_TASK \
  -O gvcf/$s.chr22.g.vcf.gz
log "$s ($pop/$sp) done"
