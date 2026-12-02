#!/bin/bash
# Run once on the LOGIN node:  bash ~/pgi_placebo/00_setup.sh
# Builds the conda env, the directory tree, and the sample lists. ~10-20 min.
set -euo pipefail
source "$(dirname "$0")/config.sh"

mkdir -p "$WORK"/{meta,raw,pgen,qc,struct/admixture,scores,ref,cram,gvcf,gatk,results,logs}
mkdir -p "$PROJ/logs"

# 1. conda / mamba
if ! command -v conda >/dev/null 2>&1 && [ ! -x "$MINIFORGE/bin/conda" ]; then
  log "No conda found; installing Miniforge to $MINIFORGE"
  curl -fsSL -o /tmp/mf_$USER.sh https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
  bash /tmp/mf_$USER.sh -b -p "$MINIFORGE"; rm -f /tmp/mf_$USER.sh
fi
if [ -x "$MINIFORGE/bin/conda" ]; then source "$MINIFORGE/etc/profile.d/conda.sh"; else source "$(conda info --base)/etc/profile.d/conda.sh"; fi
SOLVER=conda; command -v mamba >/dev/null 2>&1 && SOLVER=mamba

if [ ! -d "$ENV_PREFIX" ]; then
  log "Creating env at $ENV_PREFIX"
  $SOLVER create -y -p "$ENV_PREFIX" --override-channels -c conda-forge -c bioconda \
    plink2 admixture bcftools samtools htslib gatk4 wget \
    r-base=4.3 r-data.table r-ggplot2
fi
conda activate "$ENV_PREFIX"
for t in plink2 admixture bcftools samtools gatk Rscript wget; do
  printf "%-10s " "$t"; command -v $t || { echo "MISSING $t"; exit 1; }
done
plink2 --version | head -1

# 2. sample metadata
cd "$WORK/meta"
wget -q -c -O ped.txt   "$KG/20130606_g1k_3202_samples_ped_population.txt"
wget -q -c -O index2504.txt "$KG/1000G_2504_high_coverage.sequence.index"
awk -F'\t' '!/^#/{print $10}' index2504.txt | sort -u > unrelated_ids.txt
[ "$(wc -l < unrelated_ids.txt)" -eq 2504 ] || { echo "expected 2504 unrelated samples"; exit 1; }

# keep file + population table (IID POP SUPERPOP SEX)
{ echo "#IID"; cat unrelated_ids.txt; } > keep_unrelated.txt
awk 'NR==FNR{u[$1];next} FNR>1 && ($2 in u){print $2"\t"$6"\t"$7"\t"$5}' unrelated_ids.txt ped.txt \
  | sort > pop_table.tsv
{ printf "#IID\tPOP\tSUPERPOP\n"; cut -f1-3 pop_table.tsv; } > pop.pheno
{ echo "#IID"; awk '$3=="EUR"{print $1}' pop_table.tsv; } > keep_eur.txt
mkdir -p pops; rm -f pops/*.txt
awk '{print $1 > "pops/"$2".txt"}' pop_table.tsv
log "populations: $(ls pops | wc -l) (expect 26); EUR n=$(($(wc -l < keep_eur.txt)-1))"

# 3. GATK validation samples: first sample of the first two populations (alphabetical) in each superpopulation
sort -k3,3 -k2,2 -k1,1 pop_table.tsv | awk '!seenpop[$2]++' | awk 'n[$3]++<2{print $1"\t"$2"\t"$3}' > gatk_pick.tsv
awk -F'\t' 'NR==FNR{want[$1]=$0;next} !/^#/ && ($10 in want) && !done[$10]++{print want[$10]"\t"$1}' gatk_pick.tsv index2504.txt \
  | sed 's#ftp://#https://#' > gatk_samples.tsv
cat gatk_samples.tsv
[ "$(wc -l < gatk_samples.tsv)" -eq 10 ] || { echo "expected 10 GATK samples"; exit 1; }

log "Setup done. Next: bash $PROJ/01_download.sh  (see README)"
