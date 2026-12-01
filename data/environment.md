# Shared environment (Easley)

Everyone runs the same code, the same Python packages and the same cluster modules, so results are comparable across DMR sets.

## 1. Cluster modules

Used by the raw-read steps (06 to 08b):

```bash
module load sratoolkit/2.11.0 bowtie2/2.4.2 samtools/1.19 bedtools/2.30.0
```

SLURM settings: `#SBATCH --partition=general` in every script.

## 2. Python environment (one per person, same definition)

Create once:

```bash
module avail python          # pick the anaconda/miniconda module listed
module load <python module>
conda env create -f environment.yml
conda activate dmr-reuse
```

Update after someone changes `environment.yml`:

```bash
conda env update -f environment.yml --prune
```

Inside SLURM scripts, activate before running Python:

```bash
module load <python module>
source activate dmr-reuse     # or: conda activate dmr-reuse
```

## 3. Folders

| What | Where | In Git? |
| --- | --- | --- |
| Code, DMR tables, metadata, QC log, docs | `~/dmr-reuse` (your clone) | yes |
| Genome, annotation, GD18/sperm methylation | `~/dmr-reuse/data/genome`, `data/annot`, `data/methyl` | no (`scripts/00_download.sh`) |
| SRA, FASTQ, BAM, window counts | `/scratch/$USER/medip` | no |
| Bowtie2 rn6 index | `/scratch/$USER/medip/index` | no |

`/scratch` is not backed up and may be purged; keep only files that can be regenerated there.

## 4. First-time setup checklist

```bash
git clone git@github.com:thr0012/week_12_data_reuse_TRDS.git ~/dmr-reuse
cd ~/dmr-reuse
conda env create -f environment.yml && conda activate dmr-reuse
bash scripts/00_download.sh                       # rn6, RepeatMasker, simpleRepeat, gap, CpG islands, GD18/sperm
python3 scripts/01_check_assembly.py data/genome/rn6.fa.gz data/methyl/gd18/GSM6801701*.cov.gz
python3 tests/make_test_data.py /tmp/td           # synthetic test, about 1 minute
```

sratoolkit needs a config file once (otherwise "not configured"):

```bash
mkdir -p ~/.ncbi
printf '/LIBS/GUID = "%s"\n/config/default = "false"\n/repository/user/cache-disabled = "true"\n' "$(uuidgen)" > ~/.ncbi/user-settings.mkfg
```

## 5. Agents (Claude Code or similar)

- Shared rules: `CLAUDE.md` (tracked). Read it at the start of every session.
- Personal notes: `CLAUDE.local.md` (in `.gitignore`), for your paths, your assigned sets and reminders.
- Agents work on a branch and open a PR; they do not push to `main`.
