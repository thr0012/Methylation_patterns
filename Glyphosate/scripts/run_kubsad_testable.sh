#!/usr/bin/env bash
#SBATCH --partition=general
#SBATCH --job-name=kub_test
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=kub_test_%j.log
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
module load python/anaconda/3.11.7
D=data; P=dmr_escape_v2.py; K=results_medip/Kubsad2019_100bp
FIX="--univ-match bin --univ-anchor uniform --cov-denom testable --min-univ 0"
COMMON="--genome $D/genome/rn6.fa.gz --gap $D/annot/gap.txt.gz --rmsk $D/annot/rmsk.txt.gz \
  --simple $D/annot/simpleRepeat.txt.gz --cpgi $D/annot/cpgIslandExt.txt.gz --n-perm 1000"
for s in Kubsad2019_F1 Kubsad2019_F2 Kubsad2019_F3; do
  python3 $P $COMMON $FIX --dmrs $D/dmrs/${s}_DMRs.tsv --universe $K/testable_windows.bed.gz \
    --label "$s testfrac" --out robustness/${s}_testfrac
  python3 $P $COMMON $FIX --dmrs $D/dmrs/${s}_DMRs.tsv --universe $K/testable_windows.bed.gz \
    --coverage $K/window_mean_count.bg.gz --label "$s testfrac_cov" --out robustness/${s}_testfrac_cov
done
f(){ awk -F'\t' '$2=="Artifact-prone (union)"{printf "%.2f",$8}' $1/enrichment.tsv; }
echo "=== KUBSAD 100 bp, three backgrounds ==="
printf '%-18s %8s %9s %12s %10s\n' set genome testfrac testfrac_cov n_tested
for s in Kubsad2019_F1 Kubsad2019_F2 Kubsad2019_F3; do
  n=$(python3 -c "import json;print(json.load(open('robustness/${s}_testfrac_cov/report.json'))['n_dmrs_tested'])")
  printf '%-18s %8s %9s %12s %10s\n' "$s" "$(f results/$s)" "$(f robustness/${s}_testfrac)" \
    "$(f robustness/${s}_testfrac_cov)" "$n"
done
