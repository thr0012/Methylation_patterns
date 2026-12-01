#!/usr/bin/env bash
#SBATCH --partition=general
#SBATCH --job-name=medip_aln
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=10:00:00
#SBATCH --array=1-10
#SBATCH --output=medip_aln_%A_%a.log
# Step 8b: one array task per sample: SRA -> FASTQ -> Bowtie2 (Skinner settings: default + --no-unal)
# -> primary alignments, PCR duplicates removed (MEDIPS uniq = 1)
# -> fragments -> fragment counts in WIN bp windows (the grid of the paper's MEDIPS run).
#    paired-end: fragment = pair start to mate end (proper pairs only)
#    single-end: fragment = read extended to EXT bp from its 5' end, strand aware (MEDIPS extend)
# Settings by environment variable (defaults = McBirney 2017 run):
#   SUBSET  sample table, first column = SRR     (medip/subset.tsv)
#   S       scratch folder for this dataset      (/scratch/$USER/medip)
#   WIN     window size in bp                    (100)
#   EXT     MEDIPS extend for single-end reads   (50)
#   IDX     Bowtie2 index prefix                 (/scratch/$USER/medip/rn6_bt2/rn6, from step 7)
# McBirney: sbatch 08b_align_count.sh
# Recount an aligned study with another window: mv $S/counts $S/counts_<old WIN>, then the same command with
# the new WIN (alignment is skipped when the BAM index exists).
# Thorson:  sbatch --array=1-10 --export=ALL,SUBSET=medip_thorson/subset.tsv,S=/scratch/$USER/medip_thorson,WIN=1000 \
#             scripts/08b_align_count.sh
set -euo pipefail
module load sratoolkit/2.11.0 bowtie2/2.4.2 samtools/1.19 bedtools/2.30.0
cd "${SLURM_SUBMIT_DIR:-.}"
SUBSET=${SUBSET:-medip/subset.tsv}
S=${S:-/scratch/$USER/medip}
WIN=${WIN:-100}
EXT=${EXT:-50}
IDX=${IDX:-/scratch/$USER/medip/rn6_bt2/rn6}
T=$S/tmp_$SLURM_ARRAY_TASK_ID
mkdir -p $S/bam $S/counts $T
SRR=$(tail -n +2 "$SUBSET" | sed -n "${SLURM_ARRAY_TASK_ID}p" | cut -f1)
[ -n "$SRR" ] || { echo "no sample for task $SLURM_ARRAY_TASK_ID"; exit 0; }
echo "[$(date +%T)] $SRR  (WIN=$WIN, S=$S)"

# shared window grid on canonical chromosomes (built once, by whichever task gets there first)
G=$S/windows${WIN}.bed
if [ ! -s $G ]; then
  grep -E $'^chr([0-9]+|X|Y)\t' data/genome/rn6.chrom.sizes | sort -k1,1 > $T/genome.txt
  bedtools makewindows -g $T/genome.txt -w $WIN | sort -k1,1 -k2,2n > $T/windows.bed
  mv -n $T/windows.bed $G
fi
while [ ! -s $G ]; do sleep 30; done

if [ -s $S/bam/$SRR.bam.bai ]; then
  # already aligned (for example a recount with another WIN): reuse the BAM, read the layout from its flags
  [ "$(samtools view -c -f 1 $S/bam/$SRR.bam chr1:1-10000000)" -gt 0 ] && LAYOUT=paired || LAYOUT=single
  echo "reusing $S/bam/$SRR.bam (layout: $LAYOUT)"
else
  # SRA file: $S/sra/SRR/SRR.sra (step 8a) or fall back to the McBirney folder layout
  SRA=$S/sra/$SRR/$SRR.sra
  [ -s $SRA ] || SRA=$S/sra/$SRR/$SRR.sralite
  fasterq-dump --split-files -e 16 -t $T -O $T $SRA
  if [ -s $T/${SRR}_2.fastq ]; then
    LAYOUT=paired
    bowtie2 -x $IDX --no-unal -p 16 -1 $T/${SRR}_1.fastq -2 $T/${SRR}_2.fastq 2> $S/bam/$SRR.bowtie2.txt \
      | samtools view -u -f 2 -F 0x904 - \
      | samtools fixmate -m -u - - \
      | samtools sort -@ 8 -m 1G -T $T/s -u - \
      | samtools markdup -r -s - $S/bam/$SRR.bam 2> $S/bam/$SRR.markdup.txt
  else
    LAYOUT=single
    FQ=$(ls $T/${SRR}*.fastq | head -1)
    bowtie2 -x $IDX --no-unal -p 16 -U $FQ 2> $S/bam/$SRR.bowtie2.txt \
      | samtools view -u -F 0x904 - \
      | samtools sort -@ 8 -m 1G -T $T/s -u - \
      | samtools markdup -r -s - $S/bam/$SRR.bam 2> $S/bam/$SRR.markdup.txt
  fi
  samtools index $S/bam/$SRR.bam
  rm -f $T/*.fastq
  echo "layout: $LAYOUT"; cat $S/bam/$SRR.bowtie2.txt
fi

# fragments on canonical chromosomes
if [ $LAYOUT = paired ]; then
  samtools sort -n -@ 8 -m 1G -T $T/n $S/bam/$SRR.bam \
    | bedtools bamtobed -bedpe -i - 2> /dev/null \
    | awk -v OFS='\t' '$1==$4 && $1 ~ /^chr([0-9]+|X|Y)$/ {s=($2<$5?$2:$5); e=($3>$6?$3:$6); print $1,s,e}' \
    | sort -k1,1 -k2,2n -S 4G -T $T > $T/frag.bed
else
  bedtools bamtobed -i $S/bam/$SRR.bam \
    | awk -v OFS='\t' -v x=$EXT '$1 ~ /^chr([0-9]+|X|Y)$/ {
        if ($6=="+") {s=$2; e=$2+x} else {e=$3; s=$3-x; if (s<0) s=0}; print $1,s,e}' \
    | sort -k1,1 -k2,2n -S 4G -T $T > $T/frag.bed
fi
echo "fragments: $(wc -l < $T/frag.bed)"
bedtools intersect -a $G -b $T/frag.bed -c -sorted | cut -f4 | gzip > $S/counts/$SRR.counts.gz
rm -rf $T
echo "[$(date +%T)] done $SRR"
