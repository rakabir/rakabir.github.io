#!/bin/bash
#SBATCH --job-name=pgi_struct
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=3:00:00
#SBATCH --output=logs/structure.out
# PCA (all 2,504; and EUR only for the within-Europe test), Hudson F_ST between all
# population pairs, and the thinned PLINK 1 input for ADMIXTURE.
set -euo pipefail
source "$PROJ/config.sh"; activate; cd "$WORK"
T=$SLURM_CPUS_PER_TASK; M=22000

plink2 --threads $T --memory $M --pfile qc/pruned --pca 10 --out struct/pca
plink2 --threads $T --memory $M --pfile qc/pruned --keep meta/keep_eur.txt --maf 0.05 --pca 4 --out struct/pca_eur

plink2 --threads $T --memory $M --pfile qc/pruned --pheno meta/pop.pheno \
  --fst POP method=hudson --out struct/fst_pop
plink2 --threads $T --memory $M --pfile qc/pruned --pheno meta/pop.pheno \
  --fst SUPERPOP method=hudson --out struct/fst_superpop

# ADMIXTURE needs .bed with integer chromosome codes; thin to keep run time to hours
plink2 --threads $T --memory $M --pfile qc/pruned --thin-count $ADMIX_SNPS --seed $SEED \
  --output-chr 26 --make-bed --out struct/admix_input
log "structure done"
