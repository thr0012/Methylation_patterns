#!/usr/bin/env bash
#SBATCH --partition=general
#SBATCH --job-name=kubsad_h2
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=04:00:00
#SBATCH --output=kubsad_h2_%j.log
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
module load python/anaconda/3.11.7
D=data
COMMON="--genome $D/genome/rn6.fa.gz --gap $D/annot/gap.txt.gz --rmsk $D/annot/rmsk.txt.gz \
  --simple $D/annot/simpleRepeat.txt.gz --cpgi $D/annot/cpgIslandExt.txt.gz --n-perm 1000"
for s in Kubsad2019_F1 Kubsad2019_F2 Kubsad2019_F3; do
  echo "=== $s  $(date +%H:%M:%S) ==="
  python3 scripts/dmr_escape.py $COMMON --dmrs $D/dmrs/${s}_DMRs.tsv \
    --label "Kubsad 2019 ${s} (glyphosate vs control)" --out results/${s}
done
echo "=== assembling results_glyphosate/ ==="
mkdir -p results_glyphosate
for s in Kubsad2019_F1 Kubsad2019_F2 Kubsad2019_F3 \
         BenMaamar2021_S2_lineage BenMaamar2021_S3_prostate BenMaamar2021_S4_kidney \
         BenMaamar2021_S5_obesity BenMaamar2021_S6_multiple; do
  [ -d results/$s ] && cp -r results/$s results_glyphosate/ && echo "  $s"
done
python3 scripts/04_compare.py results_glyphosate
echo "=== done $(date +%H:%M:%S) ==="
