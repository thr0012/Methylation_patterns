#!/usr/bin/env bash
#SBATCH --partition=general
#SBATCH --job-name=bt2_rn6
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=bt2_rn6_%j.log
# Step 7: Bowtie2 index for rn6 (full UCSC FASTA, as the Skinner pipeline maps to the whole reference).
# Run once:  sbatch 07_bowtie2_index.sh
set -euo pipefail
module load bowtie2/2.4.2
S=/scratch/$USER/medip
mkdir -p $S/rn6_bt2
cd "${SLURM_SUBMIT_DIR:-.}"
zcat data/genome/rn6.fa.gz > $S/rn6_bt2/rn6.fa
bowtie2-build --threads 16 $S/rn6_bt2/rn6.fa $S/rn6_bt2/rn6
rm $S/rn6_bt2/rn6.fa
ls -lh $S/rn6_bt2
