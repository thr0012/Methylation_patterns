#!/usr/bin/env bash
#SBATCH --partition=general
#SBATCH --job-name=h2_testable
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=12:00:00
#SBATCH --output=h2_testable_%j.log
# Step 11 (any study): H2 for one or more DMR sets with the background restricted to MEDIPS-testable windows
# (from 09_testable_windows.py), then also matched on MeDIP coverage. Same settings as for McBirney and Thorson.
# Usage, from the study folder (it must contain data/ and dmr_escape.py, or links to them):
#   sbatch 11_run_testable.sh <results_medip_dir> <set_id> [<set_id> ...]
#   sbatch 11_run_testable.sh results_medip_kubsad Kubsad2019_F1 Kubsad2019_F2 Kubsad2019_F3
# DMR tables are read from data/dmrs/<set_id>_DMRs.tsv; outputs go to robustness/<set_id>_testfrac[_cov].
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
[ $# -ge 2 ] || { echo "usage: sbatch 11_run_testable.sh <results_medip_dir> <set_id> ..."; exit 1; }
M=$1; shift
D=data
[ -f dmr_escape.py ] && P=dmr_escape.py || P=scripts/dmr_escape.py
COMMON="--genome $D/genome/rn6.fa.gz --gap $D/annot/gap.txt.gz --rmsk $D/annot/rmsk.txt.gz \
  --simple $D/annot/simpleRepeat.txt.gz --cpgi $D/annot/cpgIslandExt.txt.gz --n-perm 1000"

for s in "$@"; do
  f=$D/dmrs/${s}_DMRs.tsv
  [ -s $f ] || { echo "missing $f"; exit 1; }
  # genome-wide run too, if not done yet, so every set has all three backgrounds
  # (includes H1 when the GD18 and sperm methylation files are present)
  H1=""; ls $D/methyl/gd18/*.cov.gz >/dev/null 2>&1 && H1="--gd18 $D/methyl/gd18/*.cov.gz --sperm $D/methyl/sperm/*.cov.gz"
  [ -s results/$s/enrichment.tsv ] || python3 $P $COMMON $H1 --dmrs $f --label "$s" --out results/$s
  python3 $P $COMMON --dmrs $f --universe $M/testable_windows.bed.gz --min-univ 0 \
    --label "$s, testable-fraction matched" --out robustness/${s}_testfrac
  python3 $P $COMMON --dmrs $f --universe $M/testable_windows.bed.gz --min-univ 0 \
    --coverage $M/window_mean_count.bg.gz \
    --label "$s, testable-fraction + coverage matched" --out robustness/${s}_testfrac_cov
done

for s in "$@"; do
  for d in results/$s robustness/${s}_testfrac robustness/${s}_testfrac_cov; do
    echo "== $d"; cut -f2,4,5,8,11 $d/enrichment.tsv | grep -E "feature|union|TRF|Simple|Low_comp|Satellite"
  done
done
