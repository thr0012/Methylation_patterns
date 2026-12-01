#!/usr/bin/env bash
#SBATCH --partition=general
#SBATCH --job-name=grid
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=03:00:00
#SBATCH --output=grid_%j.log
# Find which background definition reproduces Thais's published numbers.
# Reference set: Nilsson2020_S4_obesity, 95 DMRs retained.  Her values: testfrac 1.42, +coverage 1.53
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
module load python/anaconda/3.11.7
D=data
M=results_medip/Nilsson2020_1000bp_rebuilt
P=dmr_escape_v2.py
S=Nilsson2020_S4_obesity
COMMON="--genome $D/genome/rn6.fa.gz --gap $D/annot/gap.txt.gz --rmsk $D/annot/rmsk.txt.gz \
  --simple $D/annot/simpleRepeat.txt.gz --cpgi $D/annot/cpgIslandExt.txt.gz --n-perm 1000 \
  --dmrs $D/dmrs/${S}_DMRs.tsv --universe $M/testable_windows.bed.gz --min-univ 0"
mkdir -p grid
for m in bin overlap tol; do
  for a in testable uniform; do
    python3 $P $COMMON --univ-match $m --univ-anchor $a \
      --label "$m/$a" --out grid/${m}_${a}_nocov > /dev/null
    for d in testable length; do
      python3 $P $COMMON --univ-match $m --univ-anchor $a \
        --coverage $M/window_mean_count.bg.gz --cov-denom $d \
        --label "$m/$a/$d" --out grid/${m}_${a}_cov_${d} > /dev/null
    done
  done
done
echo "=== target: testfrac 1.42, +coverage 1.53  (n must be 95) ==="
printf '%-9s %-9s %-10s %5s %7s %7s\n' match anchor coverage n fold null
for m in bin overlap tol; do for a in testable uniform; do
  for v in nocov cov_testable cov_length; do
    d=grid/${m}_${a}_${v}
    read f n <<<"$(awk -F'\t' '$2=="Artifact-prone (union)"{printf "%.2f %.3f",$8,$5}' $d/enrichment.tsv)"
    nn=$(python3 -c "import json;print(json.load(open('$d/report.json'))['n_dmrs_tested'])")
    printf '%-9s %-9s %-10s %5s %7s %7s\n' "$m" "$a" "$v" "$nn" "$f" "$n"
  done
done; done
