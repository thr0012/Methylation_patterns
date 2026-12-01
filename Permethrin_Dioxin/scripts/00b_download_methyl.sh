#!/usr/bin/env bash
# Download the germ cell methylomes used as the escape reference (H1 test in dmr_escape.py):
#   El Omri-Charai R et al. (2023) DNA methylation dynamic in male rat germ cells during gametogenesis.
#   Development 150(13): dev201606. GEO GSE220440. Methyl-seq capture, Bismark coverage files (.cov.gz), rn6.
#
#   GD18 gonocytes      GSM6801700-GSM6801703  (4 replicates)  -> <ref>/methyl/gd18/
#   adult spermatozoa   GSM6801728-GSM6801731  (4 replicates)  -> <ref>/methyl/sperm/
#
# Run on the ASAX login node (compute nodes may have no internet). Already downloaded files are skipped,
# so the script can be re-run after an interrupted download.
# Usage: bash 00b_download_methyl.sh [ref_dir]     (default: /home/aubnxn001/finalcoll/ref)
set -euo pipefail

REF=${1:-/home/aubnxn001/finalcoll/ref}
GEO=https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6801nnn
mkdir -p "$REF/methyl/gd18" "$REF/methyl/sperm"

# folder | GSM | sample title | file name (from GSE220440_family.soft.gz)
SAMPLES=(
  "gd18|GSM6801700|GD18 Gonocytes 1|GSM6801700_NS.1590.003.SSXT96_A07.1-_18dpc.R1_bismark_bt2_pe.bismark.cov.gz"
  "gd18|GSM6801701|GD18 Gonocytes 2|GSM6801701_NS.1590.003.SSXT96_B07.2-18dpc.R1_bismark_bt2_pe.bismark.cov.gz"
  "gd18|GSM6801702|GD18 Gonocytes 3|GSM6801702_NS.1590.003.SSXT96_C07.3-18dpc.R1_bismark_bt2_pe.bismark.cov.gz"
  "gd18|GSM6801703|GD18 Gonocytes 4|GSM6801703_NS.1590.003.SSXT96_D07.4-18dpc.R1_bismark_bt2_pe.bismark.cov.gz"
  "sperm|GSM6801728|spermatozoa 1|GSM6801728_NS.1384.004.SSXT96_G06.78_SPZ_rat6.R1_bismark_bt2_pe.bismark.cov.gz"
  "sperm|GSM6801729|spermatozoa 2|GSM6801729_NS.1384.004.SSXT96_H01.89_SPZ_rat8.R1_bismark_bt2_pe.bismark.cov.gz"
  "sperm|GSM6801730|spermatozoa 3|GSM6801730_NS.1384.004.SSXT96_H03.56_SPZ_rat5.R1_bismark_bt2_pe.bismark.cov.gz"
  "sperm|GSM6801731|spermatozoa 4|GSM6801731_NS.1384.004.SSXT96_H06.84_SPZ_rat7.R1_bismark_bt2_pe.bismark.cov.gz"
)

fail=0
for s in "${SAMPLES[@]}"; do
  IFS='|' read -r dir gsm title file <<< "$s"
  dest="$REF/methyl/$dir/$file"
  echo "=== $gsm  $title"
  if [ -s "$dest" ] && gzip -t "$dest" 2>/dev/null; then
    echo "    already present, skipped"
    continue
  fi
  rm -f "$dest"                                   # remove a partial/corrupt file before retrying
  if wget -q --show-progress --tries=3 -O "$dest.part" "$GEO/$gsm/suppl/$file" && gzip -t "$dest.part"; then
    mv "$dest.part" "$dest"
  else
    echo "    FAILED: $GEO/$gsm/suppl/$file"; rm -f "$dest.part"; fail=1
  fi
done

echo
echo "Summary:"
for dir in gd18 sperm; do
  n=$(ls "$REF/methyl/$dir"/*.cov.gz 2>/dev/null | wc -l)
  echo "  $REF/methyl/$dir/  $n of 4 files"
  ls -lh "$REF/methyl/$dir"/*.cov.gz 2>/dev/null | awk '{print "    " $5 "  " $9}'
done
if [ "$fail" -ne 0 ]; then
  echo "Some downloads failed: re-run this script to retry them."; exit 1
fi
echo
echo "Next: python3 $(dirname "$0")/01_check_assembly.py $REF/genome/rn6.fa.gz $REF/methyl/gd18/GSM6801701*.cov.gz"
