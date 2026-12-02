# A placebo test for polygenic indices across human populations (BSC 526)

Do between-population differences in an educational-attainment polygenic index (PGS002538) exceed what
population structure alone produces? Each real score is compared with 500 frequency-matched placebo scores
in the 2,504 unrelated 1000 Genomes high-coverage samples; a height score (PGS002551) is the comparison.

**Results** (`results/summary.txt`, `results/table2_placebo_tests.tsv`):
- Across continents, neither score exceeds its placebos (between-population share: education p = 0.07, height p = 0.29).
- Within Europe, the height score correlates with the first European PC beyond all but one of 500 placebos (p = 0.004); education does not (p = 0.07).
- Re-calling chr22 with GATK in 10 samples matched the released genotypes at 99.98% of shared sites.

![Population means against placebo ranges](results/fig3_population_means.png)

---

## Pipeline

Scripts live in `~/pgi_placebo` on the cluster. Data goes in `/scratch/$USER/pgi_placebo`.
Everything after step 3 is submitted with one command and chained by SLURM dependencies.

## 0. Get the scripts onto the cluster
```bash
git clone --depth 1 https://github.com/rakabir/rakabir.github.io.git
cp -r rakabir.github.io/pgi_placebo ~/pgi_placebo
```
Edit the SLURM account and QOS at the top of `config.sh` for your cluster.

## 1. Setup (login node, ~15 min)
```bash
bash ~/pgi_placebo/00_setup.sh
```
This builds the conda env (plink2, admixture, bcftools, samtools, gatk4, R) and writes the
sample lists: 2,504 unrelated, 26 populations, and 10 GATK samples (first sample of the first
two populations in each continental group).

## 2. Downloads (login node, in the background; a few hours)
```bash
nohup bash ~/pgi_placebo/01_download.sh > ~/pgi_placebo/logs/download.log 2>&1 &
tail -f ~/pgi_placebo/logs/download.log
```
Downloads about 35 GB of phased-panel VCFs, the GRCh38 reference, both PGS files and the
long-range LD list. It also streams the chr22 slices of the 10 CRAMs. You can re-run it as
often as needed; finished files are skipped. Wait for `ALL DOWNLOADS DONE`.

## 3. Submit the pipeline
```bash
bash ~/pgi_placebo/submit_all.sh          # full plan
FAST=1 bash ~/pgi_placebo/submit_all.sh   # fallbacks: ADMIXTURE K=2-6, 5 GATK samples
```
| Step | Script | What it does | Expected time |
|---|---|---|---|
| 02 | convert (array 1–23) | VCF → PLINK 2, biallelic autosomal SNPs, MAF>1%, missing<2%, HWE within each population; task 23 = chrX het for the sex check | 20–60 min per chromosome |
| 03 | merge_qc | merge, LD prune (50/5/0.2, minus long-range LD/MHC), KING 0.0884, EUR frequencies | ~1 h |
| 04 | structure | PCA (all; EUR only), Hudson F_ST for every population and superpopulation pair, ADMIXTURE input (200k SNPs) | ~30 min |
| 05 | admixture (array K) | `--cv=5` | 1–4 h per K, run in parallel |
| 06 | prep_scores | match weights by position and allele, drop indels and A/T–C/G SNPs, build 500 frequency-matched placebos per trait | ~20 min |
| 07 | score (array 21) | PLINK 2 `--score`: real scores, plus 10 batches of 50 placebos per trait | ~10 min each |
| 08 | gatk_call (array 10) | HaplotypeCaller GVCF on chr22 | 1–3 h each, in parallel |
| 09 | gatk_joint | GenomicsDBImport → GenotypeGVCFs → hard filters → concordance with released calls | ~30 min |
| 10 | analysis | all tables and figures → `results/` | ~5 min |

ADMIXTURE and GATK do not block the analysis job. Re-run the analysis by hand when they finish:
```bash
cd ~/pgi_placebo && sbatch --export=ALL,PROJ=$HOME/pgi_placebo 10_analysis.slurm
```

## 4. Results to bring back
`/scratch/$USER/pgi_placebo/results/`:
- `summary.txt`: every number the paper needs
- `table1_concordance.tsv`, `table2_placebo_tests.tsv`, `score_matching.tsv`
- `fig1a/b_pca`, `fig2_admixture_K*`, `fig3_population_means`, `fig4_placebo_distributions`, plus the S1/S2 figures

```bash
scp -r rakabir@uahpc.ua.edu:/scratch/rakabir/pgi_placebo/results ~/Desktop/pgi_results
```

## Choices the proposal did not spell out
- **Data**: the 2022 phased panel from the NYGC high-coverage release (`20220422_3202_phased_SNV_INDEL_SV`). It is filtered, so the 2% missingness filter removes almost nothing.
- **Unrelated set**: the 2,504 samples in `1000G_2504_high_coverage.sequence.index`.
- **HWE**: a variant is dropped if mid-p < 1e-6 in *any* of the 26 populations.
- **ADMIXTURE**: run on a random 200,000 of the LD-pruned SNPs to keep the run time to hours.
- **Placebo window**: ±500 kb as proposed. The height score has 27k variants, and ±500 kb windows around all of them may leave a frequency bin with too few candidates. In that case the window is shrunk step by step (250, 100, 50, 25 kb) until every bin has at least 3× the variants it needs. The window actually used is reported in `score_matching.tsv`.
- **Weights**: stored on the ALT allele (sign flipped when the effect allele is REF). This shifts every score by a constant, which changes none of the statistics.
- **Statistics** (`table2_placebo_tests.tsv`):
  - between-population share of variance (ANOVA η² across 26 populations);
  - R² of the 26 population-mean scores regressed on population-mean PC1–PC4;
  - |correlation| with EUR-only PC1 and PC2 within the five European populations.
  - Each empirical p = (1 + #placebos ≥ real) / 501.
- **Expected match rate** (from a dry run on the real PGS files): about 60%. About a quarter of the education score's weights are indels, and roughly 11% are strand-ambiguous SNPs; both are dropped. That leaves about 700 education variants and about 17,000 height variants, which is enough, so the PGS002489 fallback should not be needed.
