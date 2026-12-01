# Sperm DMR repeat enrichment: dioxin and permethrin

Analysis run Nov 28, 2026; added to this repository Dec 1, 2026.

## Summary

Published F3 sperm DMRs for both exposures sit in artifact-prone repeat sequence more often than matched random regions, and for permethrin the excess grows when the DMR must lie mostly inside the repeat.

- **Permethrin + DEET:** all 5 DMR sets are enriched for artifact-prone sequence (1.4-3.3x at >= 10% overlap). At >= 50% overlap the fold rises to 2.6-7.3x in 4 of 5 sets; the multiple-disease set reaches 7.3x, and 79x for low-complexity sequence.
- **Dioxin:** only the between-lineage set (1.8x, holds at 1.9x) and obesity (1.55x, not significant at 50%) are enriched. Prostate, kidney and testis match background.
- **CpG islands** are depleted in nearly every set (0.3-0.6x).
- **Escape from GD18 erasure** (>= 30% methylation in gonocytes) is modestly enriched only in the two between-lineage sets (1.4-1.5x); no within-lineage disease set differs from background.
- **727 DMRs across the 10 sets lie >= 50% inside artifact-prone sequence**, 197 of them in the permethrin multiple-disease set (9.4% of that set).

## Data

Ten published DMR sets from rat F3 sperm (MeDIP-seq, MEDIPS 1 kb windows), all on rn6.

| Set | Paper | Comparison | DMRs | Threshold |
| --- | --- | --- | --- | --- |
| Dioxin between | Beck 2022 | F3 dioxin vs control lineage | 17,864 | p < 1e-6 |
| Dioxin prostate | Ben Maamar 2021 | F3 dioxin, disease vs none | 177 | p < 1e-4 |
| Dioxin kidney | Ben Maamar 2021 | same | 130 | p < 1e-4 |
| Dioxin obesity | Ben Maamar 2021 | same | 165 | p < 1e-4 |
| Dioxin testis | Ben Maamar 2021 | same | 123 | p < 1e-4 |
| Permethrin between | Beck 2022 | F3 permethrin + DEET vs control lineage | 8,093 | p < 1e-6 |
| Permethrin prostate | Thorson 2020 | F3 permethrin + DEET, disease vs none | 218 | p < 1e-4 |
| Permethrin kidney | Thorson 2020 | same | 463 | p < 1e-4 |
| Permethrin testis | Thorson 2020 | same | 163 | p < 1e-4 |
| Permethrin multiple | Thorson 2020 | same, multiple diseases | 2,100 | p < 1e-4 |

Reference data: rn6 genome (UCSC), RepeatMasker, TRF simpleRepeat, CpG islands and gap tracks. Methylation: GEO GSE220440 Bismark coverage files, 4 GD18 gonocyte replicates and 4 adult sperm replicates, pooled per stage.

## Methods

Each DMR set was compared with 1,000 matched random region sets, and enrichment is the observed fraction over the mean of those sets.

1. **Input checks.** Confirmed that methylation files and DMR tables use rn6 coordinates: Bismark CpG positions fall on rn6 CpGs (01), DMR starts fall on the 1-based MEDIPS 1 kb grid and inside rn6 chromosomes (02), and recounting CpGs in rn6 reproduces each table's cpg_num (03).
2. **Matched background.** For every DMR, 1,000 random regions were drawn on the same chromosome with the same length and CpG density bin (5 quantile bins of the DMRs), with < 5% N or assembly gap.
3. **H2, repeat overlap (genome-wide).** A DMR hits a track when the track covers >= 10% of its bp. Tracks: RepeatMasker classes and ERV families, TRF tandem repeats, CpG islands, and an artifact-prone union (Satellite + Simple_repeat + Low_complexity + TRF).
4. **H1, GD18 methylation escape.** Restricted to DMRs with >= 3 CpGs at pooled depth >= 5 in GD18 data; random regions drawn inside the same covered universe. Escaped = mean GD18 methylation >= 30% (also 50%, 70%); erased then restored = GD18 < 10% and sperm >= 50%.
5. **Statistics.** Two-sided empirical p from the 1,000 matched sets. The smallest reportable p is 0.002.
6. **Robustness.** H2 rerun with the overlap rule raised to >= 50% of DMR bp (--min-overlap 0.5), same seed and matching.

## Results: input checks

Every input is on rn6 with 1-based coordinates, so no liftOver was needed.

- **Methylation files (8):** 89.5-91.1% (GD18) and 93.9-95.9% (sperm) of chr1 positions are CpGs, and 100% are cytosines.
- **DMR tables (10):** all starts on the 1-based 1 kb grid (start mod 1000 = 1), all chromosomes in rn6, none past a chromosome end.
- **CpG recount (10):** recounting CpGs in rn6 reproduces cpg_num exactly for 97.7-99.2% of DMRs and within 1 CpG for 100%.

## Results: repeat enrichment (H2)

Permethrin DMRs are enriched for artifact-prone sequence in every set; dioxin DMRs only in the between-lineage and obesity sets.

- **Permethrin + DEET.** Artifact-prone fold is 1.4x (between), 1.5x (prostate), 1.7x (kidney), 1.6x (testis) and 3.3x (multiple), all p < 0.05. The multiple-disease set is driven by low-complexity (10.4x), tandem (4.2x) and simple repeats (4.0x). The between-lineage set is also enriched for LINEs (1.6x) and depleted for satellites (0.5x) and ERVK (0.6x).
- **Dioxin.** Between-lineage 1.8x (p = 0.002), driven by low-complexity (4.4x), simple (2.1x) and tandem repeats (2.0x). Obesity 1.55x (p = 0.008). Prostate, kidney and testis 0.95-1.13x, not significant.
- **CpG islands** are depleted: 0.35x and 0.26x in the two between-lineage sets, 0.46-0.62x in permethrin kidney and multiple.

Per-set heatmaps (fold over matched background, stars = p) follow.

![Permethrin + DEET DMRs vs matched background: fold per feature and set](results/Permethrin/comparison_heatmap.png)

![Dioxin DMRs vs matched background: fold per feature and set](results/Dioxin/comparison_heatmap.png)

## Results: robustness to the overlap rule

Requiring the repeat to cover >= 50% of the DMR keeps or raises the artifact-prone enrichment, so the main result is not driven by DMRs that only touch a repeat at their edge.

| Set | DMRs hit >= 10% | Fold >= 10% | DMRs hit >= 50% | Fold >= 50% | p >= 50% |
| --- | --- | --- | --- | --- | --- |
| Permethrin between | 1,564 | 1.39 | 167 | 2.61 | 0.002 |
| Permethrin prostate | 47 | 1.51 | 9 | 3.24 | 0.006 |
| Permethrin kidney | 114 | 1.71 | 22 | 3.57 | 0.002 |
| Permethrin testis | 36 | 1.55 | 3 | 1.47 | 0.66 |
| Permethrin multiple | 978 | 3.26 | 197 | 7.32 | 0.002 |
| Dioxin between | 4,539 | 1.78 | 319 | 1.90 | 0.002 |
| Dioxin prostate | 29 | 1.13 | 6 | 2.67 | 0.052 |
| Dioxin kidney | 18 | 0.95 | 0 | 0 | 0.40 |
| Dioxin obesity | 37 | 1.55 | 4 | 1.94 | 0.33 |
| Dioxin testis | 19 | 1.11 | 0 | 0 | 0.45 |

At >= 50% only 0-9 DMRs qualify in the small within-lineage sets, so a non-significant result there means too few DMRs to test, not a vanished effect. In permethrin multiple, low-complexity rises from 10.4x to 78.7x (17 DMRs) and simple repeat from 4.0x to 22.6x (69 DMRs). Figures with every repeat class follow.

![Permethrin + DEET: repeat enrichment at >= 10% (blue) vs >= 50% (orange) overlap; hollow = p >= 0.05](robustness/overlap50/Permethrin/robustness_10vs50.png)

![Dioxin: repeat enrichment at >= 10% (blue) vs >= 50% (orange) overlap; hollow = p >= 0.05](robustness/overlap50/Dioxin/robustness_10vs50.png)

## Results: escape from GD18 erasure (H1)

Only the two between-lineage sets show more DMRs escaping gonocyte erasure than matched covered regions, and the excess is small in absolute terms.

| Set | DMRs covered in GD18 | Escaped >= 30%, obs / null | Fold | p |
| --- | --- | --- | --- | --- |
| Dioxin between | 11,377 (64%) | 1.9% / 1.3% | 1.44 | 0.002 |
| Permethrin between | 3,577 (44%) | 2.3% / 1.6% | 1.51 | 0.004 |
| Dioxin within (4 sets) | 42-75 each (34-46%) | 1.5-5.0% / 1.7-2.4% | 0.68-2.44 | 0.25-1.0 |
| Permethrin within (4 sets) | 50-781 each (31-39%) | 2.0-2.7% / 1.6-2.2% | 0.97-1.70 | 0.34-1.0 |

- **Erased then restored** (GD18 < 10%, sperm >= 50%) is enriched 1.2x in permethrin between, kidney and multiple (p = 0.002) and in dioxin obesity (1.28x, p = 0.03): 45-62% of covered DMRs are reset in gonocytes and re-methylated by adult sperm, slightly more than the 45-52% of matched regions.
- Within-lineage sets have only 42-781 covered DMRs, so escape at 30% rests on 1-16 DMRs per set and has little power.

## Flagged DMRs

727 DMRs lie >= 50% inside artifact-prone sequence (core) and a further 6,654 overlap it by 10-50% (partial); these are the DMRs whose calls deserve a second look.

| Set | DMRs | Core >= 50% | Partial 10-50% | Any flagged |
| --- | --- | --- | --- | --- |
| Permethrin multiple | 2,100 | 197 (9.4%) | 781 | 46.6% |
| Permethrin kidney | 463 | 22 (4.8%) | 92 | 24.6% |
| Permethrin prostate | 218 | 9 (4.1%) | 38 | 21.6% |
| Permethrin between | 8,093 | 167 (2.1%) | 1,397 | 19.3% |
| Permethrin testis | 163 | 3 (1.8%) | 33 | 22.1% |
| Dioxin prostate | 177 | 6 (3.4%) | 23 | 16.4% |
| Dioxin obesity | 165 | 4 (2.4%) | 33 | 22.4% |
| Dioxin between | 17,864 | 319 (1.8%) | 4,220 | 25.4% |
| Dioxin kidney | 130 | 0 | 18 | 13.8% |
| Dioxin testis | 123 | 0 | 19 | 15.4% |

- **Permethrin multiple:** the most significant core DMRs map to Shld1, Stk10, Mmd2, Ankrd12 and Rapgef2 (min p 1.7e-9 to 1.5e-7); 101 of the 197 core DMRs overlap a gene.
- **Recurring genes:** Stk10 has a core DMR in 5 sets (both between-lineage sets and permethrin prostate, kidney and multiple); Pgm5 recurs in 3 permethrin sets, and Amfr, Ankrd12, Srebf2 and Epg5 in 2 each. A gene recurring across sets inside repeat sequence fits a shared artifact as well as a shared biological target.
- Gene columns differ by paper: Beck 2022 tables name a gene for every DMR, while Ben Maamar 2021 and Thorson 2020 leave it blank when no gene overlaps, so gene counts are not comparable across papers.

Full lists, one row per DMR with coordinates, p, fold change, gene and repeat types at both rules: `results/flagged_dmrs/` (one file per set, plus `all_flagged.tsv` and `summary.tsv`).

## Caveats and next steps

The enrichment shows where published DMRs fall, not why; it cannot by itself separate MeDIP artifacts from real methylation change in repeats.

- **Power:** within-lineage sets are small (123-463 DMRs, except 2,100 for permethrin multiple); only 30-46% are covered in GD18 data, which limits H1.
- **p floor:** with 1,000 matched sets the smallest p is 0.002; a rerun with 10,000 would resolve the strongest results further.
- **Mappability:** repeat DMRs may reflect MeDIP read mapping in low-complexity sequence. Checking read mappability or a bisulfite-based validation of core flagged DMRs would test this.
- **Gene annotation** differs between papers (see Flagged DMRs), so gene-level comparisons across papers need one consistent annotation.

## Files and how to reproduce

Paths below are relative to this folder. The analysis was run in a working directory on the ASAX cluster (jobs over 16 GB go to the `large` queue); `scripts/run_easley.sh` still points at that directory and its `data/<Exposure>/Betn_*`, `Within_*` layout, so set `SCRIPTS`, `DMRS` and `REF` (or edit the defaults) before re-running.

| Output | Path |
| --- | --- |
| DMR tables (extracted from the papers' supplements) | `data/dmrs/Dioxin/`, `data/dmrs/Permethrin/` |
| Input check reports | `results/assembly_check/`, `results/dmr_table_check/`, `results/dmr_assembly_check/` |
| Per-set results (enrichment.tsv, dmrs_annotated.tsv, report.json, figures) | `results/<Exposure>/<set>/` |
| Comparison heatmaps and tables | `results/<Exposure>/comparison_heatmap.png`, `comparison_table.tsv` |
| Robustness (50% overlap) | `robustness/overlap50/<Exposure>/robustness_10vs50.png`, `.tsv` |
| Flagged DMR lists | `results/flagged_dmrs/` |
| PBS job logs | `logs/` |
| Record of Claude agent use | `CLAUDE_USAGE_LOG.md` |

```bash
qsub -q large -v MODE=check scripts/run_easley.sh
qsub -q large -v MODE=within scripts/run_easley.sh
qsub -q large -v MODE=between -l select=1:ncpus=1:mem=96gb -l walltime=24:00:00 scripts/run_easley.sh
bash scripts/run_easley.sh compare
qsub -q large -v MODE=within,MIN_OVERLAP=0.5,OUT=robustness/overlap50 scripts/run_easley.sh
qsub -q large -v MODE=between,MIN_OVERLAP=0.5,OUT=robustness/overlap50 -l select=1:ncpus=1:mem=96gb -l walltime=24:00:00 scripts/run_easley.sh
OUT=robustness/overlap50 bash scripts/run_easley.sh robustfig
python3 scripts/06_flagged_dmrs.py
```

Not included (size): `gd18_meth_distributions.npz` per set (up to 78 MB; regenerated by `dmr_escape.py`), the rn6 genome and annotation tracks (`scripts/00_download.sh`), and the publishers' supplementary PDFs.

Run times on ASAX: check 6 min, within 11 min, between 14 min, each robustness job about the same.
