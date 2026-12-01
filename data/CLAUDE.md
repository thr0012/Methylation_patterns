# CLAUDE.md

Shared instructions for anyone (person or coding agent) working in this repository.
Personal notes go in `CLAUDE.local.md` (not tracked by Git).

## Project in one paragraph

We test whether sperm DMRs reported in rat transgenerational studies (Skinner lab, MeDIP-seq) are enriched in artifact-prone repeats (tandem repeats, simple repeats, low complexity, satellites) beyond what technical detection biases explain, and whether that enrichment differs between between-lineage comparisons (control vs exposed lineage) and within-lineage comparisons (disease vs no disease inside one lineage). Pilot: atrazine (McBirney 2017, Thorson 2020). Scale-up: 10 to 15 DMR sets across compounds. Hypothesis, predictions and roles: `docs/framing.md` and `docs/project_plan.md`.

## Repository layout

```
data/dmrs/            harmonized DMR tables (one TSV per DMR set, tracked)
data/genome|annot|methyl/   large public inputs (NOT tracked; scripts/00_download.sh)
metadata/studies.tsv  one row per DMR set (source of truth; the xlsx is a working copy)
qc/qc_log.tsv         one line per QC check
scripts/              numbered pipeline steps; dmr_escape.py is the core analysis
scripts/extract_pdf_tables/   one extractor per paper
tests/                synthetic data with planted signal
results/, robustness/ outputs (tracked only for small tables and final figures)
docs/                 framing, plan, environment
```

## Rules

1. **Do not change the analysis parameters without a PR discussed by the group.** Fixed settings:
   - background: same chromosome, same length, same CpG-density quintile, < 5% N; 1,000 permutations; `--seed 1`;
   - empirical p = (1 + count) / (n + 1);
   - repeat hit = at least 10% of DMR bp (robustness: 50%);
   - artifact-prone = TRF ∪ simpleRepeat ∪ Low_complexity ∪ Satellite (RepeatMasker classes);
   - raw-read control: MEDIPS settings `extend=50, shift=0, uniq=1`, testable window = summed fragments ≥ 10 × n samples.
2. **Assembly is rn6** (UCSC). Every new DMR table must pass `scripts/03_check_dmr_assembly.py` before use. If a paper used another assembly, record it in `metadata/studies.tsv` and stop; do not lift over without group agreement.
3. **DMR table format** (`data/dmrs/<set_id>_DMRs.tsv`, tab separated): `chr  start  stop  length  cpg_num  pvalue  name`. Coordinates as published (1-based start). Name file by `set_id` from `metadata/studies.tsv`.
4. **Every extracted table needs a QC line** in `qc/qc_log.tsv` for each gate: count, names, duplicates, cpg_density, window_grid, assembly, checker. The checker re-runs the extractor and compares checksums.
5. **One extractor per paper** in `scripts/extract_pdf_tables/`. Never hand-edit a DMR table; fix the extractor and rerun.
6. **Never commit** large inputs, BAM/FASTQ, `.idx.npz`, logs, or anything under `/scratch`. Check `git status` before committing.
7. **Never fabricate values.** If a field cannot be found in the paper or GEO, leave it empty and write what was checked in `notes`.
8. **Report negative and null results** the same way as positive ones.

## Git workflow

- `main` is protected: work on a branch named `<name>/<task>` (for example `samitha/glyphosate-extract`).
- One PR per DMR set or per script change. The reviewer listed in `metadata/studies.tsv` (`checker`) approves.
- Commit messages: imperative, short, say which set or script (`Add Kubsad2019_F3 extractor and QC`).
- Pull before starting work: `git pull --rebase origin main`.

## Running

- Cluster: Easley (Auburn). See `docs/environment.md`.
- Always submit with SLURM from the repository root: `sbatch scripts/<step>.sh`. Every SLURM script has `#SBATCH --partition=general`.
- Quick check before a real run: `python3 tests/make_test_data.py /tmp/td` and run `dmr_escape.py` on it (about 1 minute).

## For coding agents

- Read `docs/framing.md` before proposing analysis changes.
- Keep scripts runnable on Easley with the modules in `docs/environment.md`; do not add dependencies without updating `environment.yml`.
- Prefer small, reviewable diffs. Show the command you ran and its output when reporting a result.
- Writing style for docs: plain English, no em dashes, no promotional phrasing.
