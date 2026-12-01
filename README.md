# Detection bias, not germline escape, explains the repeat enrichment of transgenerational sperm DMRs

Reuse of published rat sperm DMR tables from environmentally induced transgenerational
inheritance studies (Skinner lab), re-tested against an independent fetal germ cell methylome,
genome annotations, and the part of the genome each study's own MeDIP-seq data could test.
Started as a Week 12 data reuse assignment on atrazine and continued as a group project across
five compounds: atrazine, methoxychlor, glyphosate, DDT and vinclozolin.

## Summary

Transgenerational epigenetic inheritance requires an epimutation to survive the erasure of DNA
methylation in the germline. Two explanations for the published sperm DMRs were tested against
each other. Under the first, the DMRs are real and sit in regions that keep their methylation
through erasure, which in rat gonocytes is at its lowest point at gestational day 18 (GD18).
Under the second, they sit in tandem and simple repeats, where MeDIP coverage depends on copy
number and mappability rather than on methylation.

The first explanation finds no support. In every DMR set tested, across five compounds, GD18
methylation over DMRs matched the methylation over background regions of the same chromosome,
length and CpG density.

The second describes where the DMRs are, but the cause is methodological. Against a genome-wide
background the enrichment is large, up to 5.2x in the McBirney F3 atrazine set. It does not
follow the comparison design: sets comparing exposed with control lineages and sets comparing
diseased with healthy males inside one lineage reach the same levels. It follows the MEDIPS
window size, 100 bp against 1000 bp. That parameter decides how much of the genome a MeDIP-seq
analysis can test at all, and the testable part is repeat-rich: for the same McBirney libraries,
6.9% of the genome at 100 bp and 35.0% at 1000 bp. Once the background is restricted to those
testable windows and matched on MeDIP coverage, McBirney F3 falls from 5.2x to 1.65x, and the
methoxychlor prostate set from 1.73x to 0.96x.

A residual enrichment of about 1.4 to 1.8 survives in particular disease sets, and it reproduces
across compounds for kidney disease (1.70x for atrazine, 1.76x for methoxychlor).

## Question

Transgenerational epigenetic inheritance requires an epimutation to survive germline DNA methylation
erasure. Two explanations for the published sperm DMRs were tested against each other:

| | Hypothesis | Prediction |
| --- | --- | --- |
| **H1** | Escape (biological persistence) | DMRs overlap regions that stay methylated in GD18 gonocytes more than matched background |
| **H2** | Detection or genomic artifact | DMRs are enriched in tandem, simple and low-complexity repeats, where MeDIP coverage depends on copy number and mappability |
| **H0** | No association | DMR distribution matches the background for both |

The project then added a third question that turned out to matter more than either: **how much of the
apparent repeat enrichment is explained by which windows MEDIPS could test at all.**

## Main results

**1. No evidence that DMRs escape reprogramming (H1).** In every DMR set, GD18 methylation at DMRs
matched the background (median about 3%). Only McBirney F3 showed a marginal excess at the 30%
threshold (15 of 387 covered DMRs, 1.8x, p = 0.036), not robust to multiple testing.

**2. Large repeat enrichment against a genome-wide background, and it tracks the MEDIPS window size,
not the study design.** McBirney atrazine vs control: 3.7x (F1), 2.8x (F2), 5.2x (F3); 72% of F3 DMRs
have at least 10% of their bp in artifact-prone repeats against 14% for matched background. The window
size of each study can be read off the published coordinates, which separates design from method
without new sequencing:

| Design | Window | Studies | Artifact-prone fold |
| --- | --- | --- | --- |
| Between lineages | 100 bp | McBirney, Kubsad, Skinner 2018 | 2.76 to 6.07 |
| Within lineage | 100 bp | King 2019 (DDT) | 2.43 to 4.36 in 5 of 6 sets |
| Within lineage | 1000 bp | Thorson, Nilsson | 0.99 to 2.32 |

Within-lineage DMR sets analysed with 100 bp windows reach the same enrichment as between-lineage sets.
The DMR lengths point the same way: in the vinclozolin F3 set, 53% of DMRs span one or two 100 bp
windows and 98% of those lie in artifact-prone repeats, against 46% for DMRs longer than 1 kb.

**3. The testable genome is not a property of the genome.** Realigning the raw MeDIP-seq reads of
each study (10 to 12 libraries, fixed seed) and applying the MEDIPS minRowSum rule:

| Study (design) | Window | Fragments per library | Genome testable |
| --- | --- | --- | --- |
| McBirney 2017, atrazine (between lineages) | 100 bp | 22.3 M | 6.9% |
| McBirney 2017, same libraries recounted | 1000 bp | 22.3 M | 35.0% |
| Nilsson 2020, methoxychlor (within lineage) | 1000 bp | 14.4 M | 15.8% |
| Kubsad 2019, glyphosate (between lineages) | 1000 bp | 17.4 M | 15.5% |
| Ben Maamar 2021, glyphosate (within lineage) | 1000 bp | 17.2 M | 17.7% |
| Thorson 2020, atrazine (within lineage) | 1000 bp | 28.4 M | 61.0% |

Window size alone changes it fivefold with the data held constant, and at a fixed window the range
across studies follows sequencing depth. The testable universe therefore has to be estimated per study.

**4. Most of the enrichment is detection bias.** With the background restricted to testable windows and
matched on MeDIP coverage, McBirney F3 falls from 5.18 to **1.65**, and methoxychlor prostate falls from
1.73 (p = 0.002) to **0.96** (p = 0.90). The contrast between the between-lineage and within-lineage
designs largely disappears.

**5. What remains is disease-specific and reproduces across compounds.** Across nine within-lineage DMR
sets of two compounds, only kidney disease keeps an enrichment that survives correction, at almost the
same size in both: **1.70** (atrazine) and **1.76** (methoxychlor). Multiple disease is null in both
(1.09 and 1.08).

![Fold enrichment under three backgrounds](robustness/fold_by_background.png)

Full numbers: `robustness/union_summary.tsv`. Methods and results write-up: `docs/methods_results.md`.

## Data

All public, all coordinates on rn6 (Rnor_6.0). One row per DMR set in `metadata/studies.tsv`.

| Role | Study | DMR sets used | Accession |
| --- | --- | --- | --- |
| DMRs, between lineages | McBirney et al. 2017 (atrazine) | F1 (519, p<1e-6), F2 (431, p<1e-5), F3 (958, p<1e-9); 100 bp windows | GSE98683 |
| DMRs, between lineages | Kubsad et al. 2019 (glyphosate) | F1 (264), F2 (172), F3 (378), p<1e-6; 100 bp windows | GSE118557 |
| DMRs, within lineage | Thorson et al. 2020 (atrazine) | lean 301, kidney 261, testis 693, puberty 322, multiple 336; p<1e-4, 1000 bp | GSE156530 |
| DMRs, within lineage | Nilsson et al. 2020 (methoxychlor) | prostate 190, kidney 216, obesity 180, multiple 404; p<1e-4, 1000 bp | GSE158086 |
| DMRs, within lineage | Ben Maamar et al. 2021 (glyphosate) | prostate 242, kidney 180, obesity 250, multiple 345; p<1e-4, 1000 bp | GSE152678 |
| Germline methylation | El Omri-Charai et al. 2023 | Methyl-seq capture, GD18 gonocytes and spermatozoa, 4 replicates each | GSE220440 |
| Annotation | UCSC rn6 | RepeatMasker, simpleRepeat (TRF), gap, cpgIslandExt (no segmental duplication track exists for rn6) | UCSC |

DMR tables were published as PDF supplements and are extracted by script, never edited by hand
(`scripts/extract_pdf_tables/extract_skinner_table.py` handles both table layouts used by these papers,
and PDF, XLSX or CSV input). Every table passes the QC gates logged in `qc/qc_log.tsv`.

## Method

1. **Matched permutation background.** For each DMR, 1,000 random regions on the same chromosome, same
   length, same CpG density quintile (CpGs counted in rn6), less than 5% N or assembly gap.
   Fold = observed / null mean; empirical two-sided p = (1 + extreme null sets) / 1001, so the smallest
   attainable p is about 0.002. Fixed seed, so reruns are identical.
2. **H2.** A DMR hits an annotation when at least 10% of its bp overlap it (robustness: 50%).
   Artifact-prone union = TRF, simple repeats, low complexity, satellites.
3. **H1.** Only DMRs with at least 3 CpGs covered in the GD18 data are tested, with the background drawn
   inside the same covered universe, so the capture design cannot drive the result.
4. **Testable universe.** Raw reads realigned to rn6 (Bowtie2, default plus `--no-unal`), proper pairs,
   duplicates removed (MEDIPS `uniq = 1`), one fragment per pair, counted in the window size of the
   source paper. A window is testable when the summed count is at least 10 times the number of libraries.
5. **Restricted backgrounds.** H2 repeated with the background limited to testable windows and matched on
   the testable fraction of each region, then additionally on MeDIP coverage (quintiles).

The pipeline is checked on synthetic data with planted signal (`tests/make_test_data.py`): planted
enrichments of about 5x and 6x are recovered while unplanted classes stay near 1x.

## Repository layout

```
scripts/
  00_download.sh            rn6 genome, UCSC tracks, GEO sample lists
  01..03_check_*            assembly and DMR table checks
  dmr_escape.py             H1 and H2 with matched permutations (core analysis)
  04_compare.py             cross-set table and heatmap
  05_robustness_figure.py   F3 at 10% vs 50% overlap
  06_survey_medip.sh        survey a GEO series: samples, SRA runs, characteristics
  06b_pick_subset_generic.py  balanced library subset for realignment (any study)
  07_bowtie2_index.sh       rn6 Bowtie2 index
  08a_download.sh           SRA download
  08b_align_count.sh        align and count fragments per window (reuses existing BAMs)
  09_testable_windows.py    MEDIPS-testable windows and coverage track
  11_run_testable.sh        H2 under the three backgrounds, any DMR set
  12_check_untestable_dmrs.py  DMRs outside testable windows: repeats, per-male concentration
  13a_union_summary.py      combined table across studies
  13_fold_by_background_figure.py  the figure above
  collect_for_github.sh     stage the study folders into this repository layout
  extract_pdf_tables/       one extractor per paper, plus the generic one
data/dmrs/                  extracted DMR tables (rn6, 1-based)
metadata/studies.tsv        one row per DMR set: design, window, thresholds, accessions, owner
metadata/medip_subsets/     which libraries were realigned per study
qc/qc_log.tsv               one line per QC gate
results/<set>/              genome-wide enrichment, annotated DMRs, report, figures
robustness/<set>_testfrac[_cov]/   restricted-background runs
robustness/union_summary.tsv       all sets, all three backgrounds
results_medip/<study>/      testable-window summaries, untestable-DMR checks
docs/                       framing, plan, environment, how to run a new study, methods and results
tests/make_test_data.py     synthetic data with planted signal
```

## Reproduce

Environment: `environment.yml` (Python 3.11, numpy, pandas, matplotlib, openpyxl, pdfplumber).
Cluster steps also need sratoolkit, Bowtie2, samtools and bedtools; see `docs/environment.md`.

```bash
conda env create -f environment.yml && conda activate dmr-reuse
bash scripts/00_download.sh                 # rn6, annotations, GD18 and sperm methylation
python3 tests/make_test_data.py /tmp/td     # pipeline test, about 1 minute
sbatch scripts/run_easley.sh all            # all DMR sets, genome-wide
```


## Status

Done: atrazine (McBirney, Thorson) and methoxychlor (Nilsson) through all three backgrounds, including
the raw-read control; glyphosate libraries realigned; Kubsad DMR tables extracted and validated.

Open:

- Kubsad glyphosate uses 100 bp windows, so its testable universe has to be recomputed at 100 bp before
  its H2 runs (`mv` the counts folder and rerun `08b` with `WIN=100`; the alignments are reused).
- Ben Maamar 2021 Supplementary Table S2 is a between-lineage comparison analysed with 1000 bp windows in
  the same study and the same males as its within-lineage sets. It is the one data set that separates
  design from window size without comparing studies, and it has not been extracted yet.
- Between-lineage methoxychlor has no MeDIP-seq DMR list (Supplementary Table S1 of Nilsson et al. 2020
  is a pathology table), and GSE158086 contains no control-lineage males.

## Team and workflow

Group project: Thais (lead, atrazine and methoxychlor, raw-read controls), Samitha (glyphosate),
Nabin (permethrin and DEET), Somraj (DDT). Owners and reviewers per DMR set are in
`metadata/studies.tsv`. Branch plus pull request, reviewed by the listed checker; shared agent rules in
`CLAUDE.md`, personal notes in an untracked `CLAUDE.local.md`.

## Limitations

- **A DMR enters the restricted tests only if part of it is testable** in the realigned subset: 91% of
  McBirney F3 DMRs, 73% of Thorson DMRs, but only 51% of Nilsson DMRs. The methoxychlor result describes
  the better-covered half of its sets.
- **The subsets are 10 to 12 libraries**, not every library of each study, so the testable universe is an
  estimate. The criterion is a per-library average, which makes a balanced subset a fair estimator.
- **No direct test of genetic divergence.** Without input or whole-genome sequencing of the lineages,
  copy number and repeat length differences can only be inferred from where DMRs fall.
- **GD18 is a population average**, so a gonocyte subpopulation that escaped erasure would be diluted,
  and the capture covers only 22 to 43% of DMRs depending on the set.
- **Between-lineage studies sequenced DNA pools** for some generations, so a library is not an animal.
- **Multiple testing.** Many features are tested per set; only results far below p = 0.05 and consistent
  across sets are interpreted.

## References

1. McBirney M, King SE, Pappalardo M, et al., Skinner MK (2017). Atrazine induced epigenetic transgenerational inheritance of disease, lean phenotype and sperm epimutation pathology biomarkers. *PLoS ONE* 12(9): e0184306. https://doi.org/10.1371/journal.pone.0184306
2. Thorson JLM, Beck D, Ben Maamar M, Nilsson EE, McBirney M, Skinner MK (2020). Epigenome-wide association study for atrazine induced transgenerational DNA methylation and histone retention sperm epigenetic biomarkers for disease. *PLoS ONE* 15(12): e0239380. https://doi.org/10.1371/journal.pone.0239380
3. Nilsson EE, Thorson JLM, Ben Maamar M, Beck D, Skinner MK (2020). Epigenome-wide association study (EWAS) for potential transgenerational disease epigenetic biomarkers in sperm following ancestral exposure to the pesticide methoxychlor. *Environmental Epigenetics* 6(1): dvaa020. https://doi.org/10.1093/eep/dvaa020
4. Kubsad D, Nilsson EE, King SE, Sadler-Riggleman I, Beck D, Skinner MK (2019). Assessment of glyphosate induced epigenetic transgenerational inheritance of pathologies and sperm epimutations: generational toxicology. *Scientific Reports* 9: 6372. https://doi.org/10.1038/s41598-019-42860-0
5. Ben Maamar M, Beck D, Nilsson EE, Kubsad D, Skinner MK (2021). Epigenome-wide association study for glyphosate induced transgenerational sperm DNA methylation and histone retention epigenetic biomarkers for disease. *Epigenetics* 16(10): 1150-1167. https://doi.org/10.1080/15592294.2020.1853319
6. El Omri-Charai R, Gilbert I, Prunier J, Desmarais R, Ghinet MG, Robert C, Boissonneault G, Delbès G (2023). DNA methylation dynamic in male rat germ cells during gametogenesis. *Development* 150(13): dev201606. https://doi.org/10.1242/dev.201606
7. Guerrero-Bosagna C, Settles M, Lucker B, Skinner MK (2010). Epigenetic transgenerational actions of vinclozolin on promoter regions of the sperm epigenome. *PLoS ONE* 5(9): e13100. https://doi.org/10.1371/journal.pone.0013100
8. Lienhard M, Grimm C, Morkel M, Herwig R, Chavez L (2014). MEDIPS: genome-wide differential coverage analysis of sequencing data derived from DNA enrichment experiments. *Bioinformatics* 30(2): 284-286. https://doi.org/10.1093/bioinformatics/btt650


