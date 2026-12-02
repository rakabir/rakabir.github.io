#!/bin/bash
# All internet access happens here, so it works even if compute nodes are offline.
# Run on the login node in the background (downloading is light; it is waiting, not computing):
#   nohup bash ~/pgi_placebo/01_download.sh > ~/pgi_placebo/logs/download.log 2>&1 &
# Safe to re-run: finished files are skipped, partial files resume.
# Total: ~30-40 GB of VCF + 3.2 GB reference + ~10 x 1-2 GB chr22 CRAM slices.
set -uo pipefail
source "$(dirname "$0")/config.sh"
activate
cd "$WORK"

fetch() {  # fetch URL DEST ; retries, resumes, verifies non-empty
  local url=$1 dest=$2 i
  [ -s "$dest" ] && [ ! -e "$dest.part" ] && return 0
  for i in 1 2 3 4 5; do
    touch "$dest.part"
    if wget -q -c -O "$dest" "$url"; then rm -f "$dest.part"; return 0; fi
    log "retry $i: $url"; sleep $((i*20))
  done
  log "FAILED: $url"; return 1
}
export -f fetch log

# 1. small files: scores and long-range LD regions
for id in $PGS_EDU $PGS_HEIGHT; do
  fetch "$PGS_URL/$id/ScoringFiles/Harmonized/${id}_hmPOS_GRCh38.txt.gz" "meta/${id}_hmPOS_GRCh38.txt.gz"
done
fetch "$HIGHLD_URL" meta/highld_hg38.txt
log "small files done"

# 2. the phased panel, 4 chromosomes at a time (VCF + .tbi)
for c in $(seq 1 22) X; do
  f=$(panel_vcf $c); echo "$PANEL/$f raw/$f"; echo "$PANEL/$f.tbi raw/$f.tbi"
done | xargs -P 4 -n 2 bash -c 'fetch "$0" "$1"'
log "panel VCFs done: $(ls raw/*.vcf.gz | wc -l) of 23"

# 3. reference (needed to decode CRAMs and for GATK)
fetch "$REF_URL" "$REF"
fetch "$REF_URL.fai" "$REF.fai"
[ -s "${REF%.fa}.dict" ] || samtools dict -o "${REF%.fa}.dict" "$REF"
log "reference done"

# 4. chr22 slices of the 10 validation CRAMs, streamed (only chr22 is transferred)
while IFS=$'\t' read -r s pop sp url; do
  out=cram/$s.chr22.bam
  [ -s "$out.bai" ] && continue
  log "slicing $s ($pop/$sp)"
  ( cd cram && samtools view -@2 -b -T "$REF" -o "$s.chr22.bam" "$url" chr22 ) \
    && samtools index cram/$s.chr22.bam || log "FAILED slice $s"
done < meta/gatk_samples.tsv
rm -f cram/*.crai
log "ALL DOWNLOADS DONE"
ls -lh raw cram | head -70
