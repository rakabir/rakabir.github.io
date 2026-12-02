#!/bin/bash
# Check every panel VCF/.tbi against the md5 checksums EBI publishes, and re-download any that
# do not match from scratch (no resume). Run on the login node inside tmux:
#   tmux new -s verify
#   bash ~/pgi_placebo/01b_verify.sh 2>&1 | tee ~/pgi_placebo/logs/verify.log
# Ends with "ALL VERIFIED" when every file matches.
set -uo pipefail
source "$(dirname "$0")/config.sh"
cd "$WORK/raw"
wget -q -O manifest.txt "$PANEL/20220804_manifest.txt"
awk '{print $2"  "$1}' manifest.txt > manifest.md5

check() {  # prints names of files whose md5 does not match (or are missing)
  awk '{print $2}' manifest.md5 | xargs -P 4 -I{} sh -c \
    'want=$(awk -v f="{}" "\$2==f{print \$1}" manifest.md5); got=$( [ -f "{}" ] && md5sum "{}" | cut -d" " -f1 ); [ "$want" = "$got" ] || echo "{}"'
}

for round in 1 2 3 4; do
  log "md5 check round $round (takes ~10 min)"
  bad=$(check | sort)
  if [ -z "$bad" ]; then log "ALL VERIFIED: $(wc -l < manifest.md5) files match"; exit 0; fi
  log "bad or missing: $(echo "$bad" | wc -l)"; echo "$bad"
  echo "$bad" | xargs -P 4 -I{} sh -c 'rm -f "{}" "{}.part"; wget -q -O "{}" "'"$PANEL"'/{}" || echo "wget failed: {}"'
done
log "STILL BAD after 4 rounds:"; check
exit 1
