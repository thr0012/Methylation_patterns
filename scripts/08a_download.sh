#!/usr/bin/env bash
# Step 8a: download the subset from SRA. Run on the LOGIN node (compute nodes may have no internet):
#   nohup bash 08a_download.sh medip/subset.tsv > download.log 2>&1 &
set -euo pipefail
module load sratoolkit/2.11.0
S=/scratch/$USER/medip/sra
mkdir -p $S
tail -n +2 "$1" | cut -f1 | while read -r SRR; do
  if [ -s "$S/$SRR/$SRR.sra" ]; then echo "have $SRR"; continue; fi
  echo "[$(date +%T)] prefetch $SRR"
  prefetch --max-size 20G -O $S "$SRR"
  vdb-validate "$S/$SRR/$SRR.sra" 2>&1 | tail -1
done
echo "[$(date +%T)] done"; du -sh $S
