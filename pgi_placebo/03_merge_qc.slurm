#!/bin/bash
#SBATCH --job-name=pgi_mergeqc
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=6:00:00
#SBATCH --output=logs/merge_qc.out
# Merge chromosomes, LD-prune (excluding long-range LD regions), check relatedness with KING,
# and compute EUR allele frequencies (used to match placebo variants).
set -euo pipefail
source "$PROJ/config.sh"; activate; cd "$WORK"
T=$SLURM_CPUS_PER_TASK; M=30000

for c in $(seq 1 22); do echo "pgen/chr$c"; done > qc/merge_list.txt
plink2 --threads $T --memory $M --pmerge-list qc/merge_list.txt pfile --make-pgen --out qc/all
cat pgen/chr*.counts.tsv | sort -n > qc/variant_counts_by_chr.tsv

# Long-range LD regions (hg38; plinkQC list incl. MHC). Fallback: MHC, 8p23 inversion, 17q21 inversion.
if [ -s meta/highld_hg38.txt ]; then
  awk '{print $1"\t"$2"\t"$3"\t"$4}' meta/highld_hg38.txt > qc/highld.bed1
else
  printf "chr6\t25391792\t33424245\tMHC\nchr8\t8105067\t12105082\tinv8p23\nchr17\t45000000\t47000000\tinv17q21\n" > qc/highld.bed1
fi

plink2 --threads $T --memory $M --pfile qc/all --exclude bed1 qc/highld.bed1 \
  --indep-pairwise 50 5 0.2 --out qc/prune
plink2 --threads $T --memory $M --pfile qc/all --extract qc/prune.prune.in --make-pgen --out qc/pruned

# Relatedness: report any pair above the 2nd-degree cutoff (0.0884). Expect none or very few.
plink2 --threads $T --memory $M --pfile qc/pruned --make-king-table --king-table-filter 0.0884 --out qc/king
log "KING pairs >= 0.0884: $(($(wc -l < qc/king.kin0)-1))"

# EUR allele frequencies for every QC'd SNP
plink2 --threads $T --memory $M --pfile qc/all --keep meta/keep_eur.txt --freq --out qc/eur
log "all: $(grep -c -v '^#' qc/all.pvar) SNPs; pruned: $(wc -l < qc/prune.prune.in)"
