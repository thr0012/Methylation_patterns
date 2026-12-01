#!/usr/bin/env bash
#SBATCH --partition=general
#SBATCH --job-name=kub100_count
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --array=1-12
#SBATCH --output=kub100_count_%A_%a.log
# Step 8c: fragment counts in WIN bp windows from BAMs that already exist, possibly in ANOTHER user's
# scratch (read-only). Same fragment definition as 08b_align_count.sh: proper pairs, duplicates already
# removed in the BAM, fragment = pair start to mate end, canonical chromosomes only. No alignment here.
#
#   SUBSET  sample table, first column = SRR
#   BAM     directory holding <SRR>.bam and <SRR>.bam.bai   (may be read-only)
#   S       YOUR scratch folder for this dataset (windows + counts are written here)
#   WIN     window size in bp
#
# Kubsad at 100 bp, BAMs from Thais's scratch:
#   sbatch --array=1-12 --export=ALL,\
# SUBSET=data/dmrs/medip_subsets/Kubsad2019_subset.tsv,\
# BAM=/scratch/thr0012/medip_kubsad/bam,\
# S=/scratch/$USER/medip_kubsad100,WIN=100 scripts/08c_count_only.sh
set -euo pipefail
module load samtools/1.19 bedtools/2.30.0
cd "${SLURM_SUBMIT_DIR:-.}"
SUBSET=${SUBSET:?set SUBSET}
BAM=${BAM:?set BAM}
S=${S:?set S}
WIN=${WIN:-100}
T=$S/tmp_$SLURM_ARRAY_TASK_ID
mkdir -p $S/counts $T
SRR=$(tail -n +2 "$SUBSET" | sed -n "${SLURM_ARRAY_TASK_ID}p" | cut -f1)
[ -n "$SRR" ] || { echo "no sample for task $SLURM_ARRAY_TASK_ID"; exit 0; }
echo "[$(date +%T)] $SRR  (WIN=$WIN, BAM=$BAM, S=$S)"
[ -s $BAM/$SRR.bam ] || { echo "missing $BAM/$SRR.bam"; exit 1; }

# shared window grid on canonical chromosomes, built once by whichever task arrives first
G=$S/windows${WIN}.bed
if [ ! -s $G ]; then
  grep -E $'^chr([0-9]+|X|Y)\t' data/genome/rn6.chrom.sizes | sort -k1,1 > $T/genome.txt
  bedtools makewindows -g $T/genome.txt -w $WIN | sort -k1,1 -k2,2n > $T/windows.bed
  mv -n $T/windows.bed $G
fi
while [ ! -s $G ]; do sleep 30; done

[ "$(samtools view -c -f 1 $BAM/$SRR.bam chr1:1-10000000)" -gt 0 ] && LAYOUT=paired || LAYOUT=single
echo "layout: $LAYOUT"
if [ $LAYOUT = paired ]; then
  samtools sort -n -@ 8 -m 1G -T $T/n $BAM/$SRR.bam \
    | bedtools bamtobed -bedpe -i - 2> /dev/null \
    | awk -v OFS='\t' '$1==$4 && $1 ~ /^chr([0-9]+|X|Y)$/ {s=($2<$5?$2:$5); e=($3>$6?$3:$6); print $1,s,e}' \
    | sort -k1,1 -k2,2n -S 4G -T $T > $T/frag.bed
else
  bedtools bamtobed -i $BAM/$SRR.bam \
    | awk -v OFS='\t' -v x=${EXT:-50} '$1 ~ /^chr([0-9]+|X|Y)$/ {
        if ($6=="+") {s=$2; e=$2+x} else {e=$3; s=$3-x; if (s<0) s=0}; print $1,s,e}' \
    | sort -k1,1 -k2,2n -S 4G -T $T > $T/frag.bed
fi
echo "fragments: $(wc -l < $T/frag.bed)"
bedtools intersect -a $G -b $T/frag.bed -c -sorted | cut -f4 | gzip > $S/counts/$SRR.counts.gz
rm -rf $T
echo "[$(date +%T)] done $SRR"
