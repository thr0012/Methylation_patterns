#!/usr/bin/env bash
#SBATCH --partition=general
#SBATCH --job-name=glyph_h2
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=06:00:00
#SBATCH --output=glyph_h2_%j.log
# Genome-wide H2 for the five Ben Maamar 2021 glyphosate DMR sets (1000 bp windows).
# S2_lineage is the between-lineage set; S3-S6 are within-lineage disease sets, same males.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
module load python/anaconda/3.11.7
D=data
COMMON="--genome $D/genome/rn6.fa.gz --gap $D/annot/gap.txt.gz --rmsk $D/annot/rmsk.txt.gz \
  --simple $D/annot/simpleRepeat.txt.gz --cpgi $D/annot/cpgIslandExt.txt.gz --n-perm 1000"
for s in S2_lineage S3_prostate S4_kidney S5_obesity S6_multiple; do
  echo "=== $s  $(date +%H:%M:%S) ==="
  python3 scripts/dmr_escape.py $COMMON \
    --dmrs $D/dmrs/BenMaamar2021_${s}_DMRs.tsv \
    --label "Ben Maamar 2021 ${s} (glyphosate)" \
    --out results/BenMaamar2021_${s}
done
echo "=== all done $(date +%H:%M:%S) ==="
