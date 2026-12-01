#!/usr/bin/env bash
#SBATCH --partition=general
#SBATCH --job-name=thorson_testable
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=08:00:00
#SBATCH --output=thorson_testable_%j.log
# Step 11: H2 for the five Thorson 2020 DMR sets with the background restricted to MEDIPS-testable 1000 bp
# windows (09_testable_windows.py on the Thorson raw reads), then also matched on MeDIP coverage.
# Same settings as step 10 (McBirney F3), so the two studies are compared under the same background.
# Run from the repository root:  sbatch scripts/11_run_testable_thorson.sh
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
D=data
M=results_medip_thorson
[ -f dmr_escape.py ] && P=dmr_escape.py || P=scripts/dmr_escape.py
COMMON="--genome $D/genome/rn6.fa.gz --gap $D/annot/gap.txt.gz --rmsk $D/annot/rmsk.txt.gz \
  --simple $D/annot/simpleRepeat.txt.gz --cpgi $D/annot/cpgIslandExt.txt.gz --n-perm 1000"

for t in S2_lean S3_kidney S4_testis S5_puberty S6_multiple; do
  python3 $P $COMMON --dmrs $D/dmrs/Thorson2020_${t}_DMRs.tsv --universe $M/testable_windows.bed.gz --min-univ 0 \
    --label "Thorson ${t}, testable-fraction matched" --out robustness/Thorson_${t}_testfrac
  python3 $P $COMMON --dmrs $D/dmrs/Thorson2020_${t}_DMRs.tsv --universe $M/testable_windows.bed.gz --min-univ 0 \
    --coverage $M/window_mean_count.bg.gz \
    --label "Thorson ${t}, testable-fraction + coverage matched" --out robustness/Thorson_${t}_testfrac_cov
done

for d in robustness/Thorson_*_testfrac robustness/Thorson_*_testfrac_cov; do
  echo "== $d"; cut -f2,4,5,8,11 $d/enrichment.tsv | grep -E "feature|union|TRF|Simple|Low_comp|Satellite"
done
