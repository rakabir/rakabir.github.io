#!/bin/bash
#SBATCH --job-name=pgi_joint
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=6:00:00
#SBATCH --output=logs/gatk_joint.out
# Joint-genotype the chr22 GVCFs, apply GATK hard filters for SNPs (too few samples for VQSR),
# then compare genotypes with the released calls for the same samples.
set -euo pipefail
source "$PROJ/config.sh"; activate; cd "$WORK"
G=gatk; rm -rf $G/db; mkdir -p $G

ls gvcf/*.chr22.g.vcf.gz | while read f; do s=$(basename $f .chr22.g.vcf.gz); printf "%s\t%s\n" $s $f; done > $G/sample_map.tsv
cut -f1 $G/sample_map.tsv > $G/samples.txt
log "joint-genotyping $(wc -l < $G/samples.txt) samples"

gatk --java-options "-Xmx20g" GenomicsDBImport --sample-name-map $G/sample_map.tsv \
  --genomicsdb-workspace-path $G/db -L chr22 --reader-threads 4
gatk --java-options "-Xmx20g" GenotypeGVCFs -R "$REF" -V gendb://$G/db -O $G/joint.chr22.vcf.gz

gatk SelectVariants -R "$REF" -V $G/joint.chr22.vcf.gz --select-type-to-include SNP -O $G/snps.raw.vcf.gz
gatk VariantFiltration -R "$REF" -V $G/snps.raw.vcf.gz -O $G/snps.filt.vcf.gz \
  -filter "QD < 2.0" --filter-name QD2 \
  -filter "FS > 60.0" --filter-name FS60 \
  -filter "MQ < 40.0" --filter-name MQ40 \
  -filter "SOR > 3.0" --filter-name SOR3 \
  -filter "MQRankSum < -12.5" --filter-name MQRankSum-12.5 \
  -filter "ReadPosRankSum < -8.0" --filter-name ReadPosRankSum-8

# filter summary
bcftools view -H $G/snps.filt.vcf.gz | cut -f7 | tr ';' '\n' | sort | uniq -c | sort -rn > $G/filter_counts.txt

# called: PASS biallelic SNPs with at least one non-ref genotype
bcftools view -f PASS -m2 -M2 -v snps -c1 -Oz -o $G/called.vcf.gz $G/snps.filt.vcf.gz
# released: same samples, sites polymorphic in them
bcftools view -S $G/samples.txt -a -c1 -Ou raw/$(panel_vcf 22) \
  | bcftools view -m2 -M2 -v snps -Oz -o $G/released.vcf.gz
bcftools index -t $G/called.vcf.gz; bcftools index -t $G/released.vcf.gz

# per-sample genotype concordance at shared sites (GCsS), plus site overlap
bcftools stats -s - $G/called.vcf.gz $G/released.vcf.gz > $G/concordance_stats.txt
bcftools isec -n=2 -w1 $G/called.vcf.gz $G/released.vcf.gz | grep -vc '^#' > $G/n_shared_sites.txt || true
{ echo "called_PASS_SNPs $(bcftools index -n $G/called.vcf.gz)"
  echo "released_SNPs    $(bcftools index -n $G/released.vcf.gz)"
  echo "shared_sites     $(cat $G/n_shared_sites.txt)"; } | tee $G/site_overlap.txt
grep -E '^GCsS' $G/concordance_stats.txt | head -20
log "concordance done"
