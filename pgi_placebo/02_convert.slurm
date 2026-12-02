#!/bin/bash
#SBATCH --job-name=pgi_convert
#SBATCH --array=1-23%8
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=4:00:00
#SBATCH --output=logs/convert_%a.out
# Tasks 1-22: VCF -> PLINK 2, biallelic autosomal SNPs, 2,504 unrelated, MAF>1%, missing<2%,
#             then HWE (mid-p < 1e-6) tested WITHIN each of the 26 populations.
# Task 23:    chrX heterozygosity per sample, used only to check reported sex.
set -euo pipefail
source "$PROJ/config.sh"; activate; cd "$WORK"
T=$SLURM_CPUS_PER_TASK

if [ "$SLURM_ARRAY_TASK_ID" -eq 23 ]; then
  f=raw/$(panel_vcf X)
  # non-PAR X (GRCh38 PAR1 ends 2,781,479; PAR2 starts 155,701,383)
  bcftools view --threads $T -S meta/unrelated_ids.txt --force-samples -r chrX:2781480-155701382 \
      -v snps -m2 -M2 -q 0.05:minor -Ou "$f" \
    | bcftools stats -s - > qc/chrX_stats.txt
  # sample nRefHom nNonRefHom nHets nHapRef nHapAlt (male non-PAR X may be coded haploid)
  grep '^PSC' qc/chrX_stats.txt | cut -f3-6,12,13 > qc/chrX_het.tsv
  log "chrX het done"; exit 0
fi

c=$SLURM_ARRAY_TASK_ID
f=raw/$(panel_vcf $c)
[ -s pgen/chr$c.pgen ] && [ -s pgen/chr$c.hwe_fail.txt ] && { log "chr$c already done"; exit 0; }

plink2 --threads $T --memory 14000 \
  --vcf "$f" --keep meta/keep_unrelated.txt \
  --snps-only just-acgt --max-alleles 2 --autosome \
  --output-chr 26 --set-all-var-ids '@:#:$r:$a' --new-id-max-allele-len 1 missing \
  --rm-dup exclude-all \
  --maf 0.01 --geno 0.02 \
  --make-pgen --out pgen/chr$c.pre

# HWE within each population; a variant fails if it fails in ANY population
: > pgen/chr$c.hwe_fail.tmp
for p in meta/pops/*.txt; do
  pop=$(basename $p .txt)
  plink2 --threads $T --memory 14000 --pfile pgen/chr$c.pre --keep $p --hardy midp --out pgen/tmp_chr${c}_$pop > /dev/null
  awk 'NR>1 && $NF < 1e-6 {print $2}' pgen/tmp_chr${c}_$pop.hardy >> pgen/chr$c.hwe_fail.tmp
  rm -f pgen/tmp_chr${c}_$pop.*
done
sort -u pgen/chr$c.hwe_fail.tmp > pgen/chr$c.hwe_fail.txt; rm pgen/chr$c.hwe_fail.tmp

plink2 --threads $T --memory 14000 --pfile pgen/chr$c.pre --exclude pgen/chr$c.hwe_fail.txt \
  --make-pgen --out pgen/chr$c
rm -f pgen/chr$c.pre.{pgen,pvar,psam}

pre=$(grep -oE '[0-9]+ variants remaining after main filters' pgen/chr$c.pre.log | head -1 | cut -d' ' -f1)
fin=$(grep -oE '[0-9]+ variants remaining after main filters' pgen/chr$c.log | head -1 | cut -d' ' -f1)
printf "%s\t%s\t%s\t%s\n" "$c" "$pre" "$(wc -l < pgen/chr$c.hwe_fail.txt)" "$fin" > pgen/chr$c.counts.tsv
log "chr$c: $pre after MAF/geno, $fin after HWE"
# raw VCFs are kept: chr22 is needed for the concordance check; delete the rest later to save space.
