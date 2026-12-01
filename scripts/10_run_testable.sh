#!/usr/bin/env bash
#SBATCH --partition=general
#SBATCH --job-name=dmr_testable
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=dmr_testable_%j.log
# Step 10: H2 again for McBirney F3, with the background restricted to MEDIPS-testable windows
# (from 09_testable_windows.py) and, in a second run, also matched on MeDIP coverage.
# Run from the folder that holds dmr_escape.py and data/:  sbatch 10_run_testable.sh
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
D=data
M=results_medip
[ -f dmr_escape.py ] && P=dmr_escape.py || P=scripts/dmr_escape.py
COMMON="--genome $D/genome/rn6.fa.gz --gap $D/annot/gap.txt.gz --rmsk $D/annot/rmsk.txt.gz \
  --simple $D/annot/simpleRepeat.txt.gz --cpgi $D/annot/cpgIslandExt.txt.gz \
  --dmrs $D/dmrs/McBirney2017_F3_DMRs.tsv --n-perm 1000"

# --min-univ 0: keep every DMR that overlaps testable windows and match the background on the DMR's
# testable fraction (DMRs merge significant windows up to 1 kb apart, so their spans include untested bp)
python3 $P $COMMON --universe $M/testable_windows.bed.gz --min-univ 0 \
  --label "McBirney F3, testable-fraction matched" --out robustness/McBirney_F3_testfrac
python3 $P $COMMON --universe $M/testable_windows.bed.gz --min-univ 0 --coverage $M/window_mean_count.bg.gz \
  --label "McBirney F3, testable-fraction + coverage matched" --out robustness/McBirney_F3_testfrac_cov
for d in robustness/McBirney_F3_testfrac robustness/McBirney_F3_testfrac_cov; do
  echo "== $d"; cut -f2,4,5,8,11 $d/enrichment.tsv | grep -E "feature|union|TRF|Simple|Low_comp|Satellite"
done
