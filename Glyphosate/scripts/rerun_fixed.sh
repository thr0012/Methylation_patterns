#!/usr/bin/env bash
#SBATCH --partition=general
#SBATCH --job-name=rerun_fixed
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=06:00:00
#SBATCH --output=rerun_fixed_%j.log
# Corrected background: uniform candidate draws, testable-fraction quintile matching,
# coverage averaged over testable bp. Reproduces Thais's published numbers.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
module load python/anaconda/3.11.7
D=data; P=dmr_escape_v2.py
FIX="--univ-match bin --univ-anchor uniform --cov-denom testable --min-univ 0"
COMMON="--genome $D/genome/rn6.fa.gz --gap $D/annot/gap.txt.gz --rmsk $D/annot/rmsk.txt.gz \
  --simple $D/annot/simpleRepeat.txt.gz --cpgi $D/annot/cpgIslandExt.txt.gz --n-perm 1000"

MX=results_medip/Nilsson2020_1000bp_rebuilt
for s in Nilsson2020_S2_prostate Nilsson2020_S3_kidney Nilsson2020_S4_obesity Nilsson2020_S5_multiple; do
  python3 $P $COMMON $FIX --dmrs $D/dmrs/${s}_DMRs.tsv --universe $MX/testable_windows.bed.gz \
    --label "$s" --out robustness/VALID2_${s}_testfrac > /dev/null
  python3 $P $COMMON $FIX --dmrs $D/dmrs/${s}_DMRs.tsv --universe $MX/testable_windows.bed.gz \
    --coverage $MX/window_mean_count.bg.gz --label "$s" --out robustness/VALID2_${s}_testfrac_cov > /dev/null
done

BM=results_medip/BenMaamar2021_1000bp_rebuilt
for s in BenMaamar2021_S2_lineage BenMaamar2021_S3_prostate BenMaamar2021_S4_kidney \
         BenMaamar2021_S5_obesity BenMaamar2021_S6_multiple; do
  python3 $P $COMMON $FIX --dmrs $D/dmrs/${s}_DMRs.tsv --universe $BM/testable_windows.bed.gz \
    --label "$s" --out robustness/${s}_testfrac > /dev/null
  python3 $P $COMMON $FIX --dmrs $D/dmrs/${s}_DMRs.tsv --universe $BM/testable_windows.bed.gz \
    --coverage $BM/window_mean_count.bg.gz --label "$s" --out robustness/${s}_testfrac_cov > /dev/null
done

f(){ awk -F'\t' '$2=="Artifact-prone (union)"{printf "%.2f",$8}' $1/enrichment.tsv; }
echo "=== VALIDATION with corrected background ==="
printf '%-26s %7s %7s %7s %7s\n' set mine_tf hers_tf mine_cov hers_cov
while read -r s a b; do
  printf '%-26s %7s %7s %7s %7s\n' "$s" "$(f robustness/VALID2_${s}_testfrac)" "$a" \
    "$(f robustness/VALID2_${s}_testfrac_cov)" "$b"
done <<T
Nilsson2020_S2_prostate 0.92 0.96
Nilsson2020_S3_kidney 1.68 1.76
Nilsson2020_S4_obesity 1.42 1.53
Nilsson2020_S5_multiple 1.03 1.08
T
echo; echo "=== GLYPHOSATE, corrected ==="
printf '%-28s %8s %9s %12s\n' set genome testfrac testfrac_cov
for s in BenMaamar2021_S2_lineage BenMaamar2021_S3_prostate BenMaamar2021_S4_kidney \
         BenMaamar2021_S5_obesity BenMaamar2021_S6_multiple; do
  printf '%-28s %8s %9s %12s\n' "$s" "$(f results/$s)" "$(f robustness/${s}_testfrac)" \
    "$(f robustness/${s}_testfrac_cov)"
done
