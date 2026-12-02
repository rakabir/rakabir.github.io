# Shared settings for every script. Source it; do not run it.
#   source ~/pgi_placebo/config.sh

# Where the scripts live (this folder, copied to the cluster) and where the big data goes.
export PROJ=${PROJ:-$HOME/pgi_placebo}
export WORK=${WORK:-/scratch/$USER/pgi_placebo}
export ENV_PREFIX=${ENV_PREFIX:-/scratch/$USER/envs/pgi}
export MINIFORGE=${MINIFORGE:-/scratch/$USER/miniforge3}

# SLURM: sbatch reads these, so every script and submit_all.sh picks them up
export SBATCH_ACCOUNT=${SBATCH_ACCOUNT:-mrmckain_grp}
export SBATCH_QOS=${SBATCH_QOS:-main}
export SBATCH_PARTITION=${SBATCH_PARTITION:-main}

# Public data sources (checked 2026-12-01)
export KG=http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage
export PANEL=$KG/working/20220422_3202_phased_SNV_INDEL_SV
export REF_URL=http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa
export PGS_URL=https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores
export HIGHLD_URL=https://raw.githubusercontent.com/meyer-lab-cshl/plinkQC/master/inst/extdata/high-LD-regions-hg38-GRCh38.txt

# Scores: name -> PGS Catalog ID
export PGS_EDU=PGS002538
export PGS_HEIGHT=PGS002551

# Analysis constants
export N_PLACEBO=500
export PLACEBO_BATCH=50
export ADMIX_SNPS=200000
export SEED=526

export REF=$WORK/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa

panel_vcf() {  # panel_vcf 22  -> file name for that chromosome
  if [ "$1" = X ]; then echo "1kGP_high_coverage_Illumina.chrX.filtered.SNV_INDEL_SV_phased_panel.v2.vcf.gz"
  else echo "1kGP_high_coverage_Illumina.chr$1.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"; fi
}

activate() {
  if [ -f "$MINIFORGE/etc/profile.d/conda.sh" ]; then source "$MINIFORGE/etc/profile.d/conda.sh"
  else source "$(conda info --base)/etc/profile.d/conda.sh"; fi
  conda activate "$ENV_PREFIX"
}

log() { echo "[$(date '+%F %T')] $*"; }
