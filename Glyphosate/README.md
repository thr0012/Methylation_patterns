# Glyphosate: repeat enrichment of sperm DMRs is detection bias, not comparison design

Owner: Samitha. Compound: glyphosate. All coordinates rn6 (Rnor_6.0).

## What this adds

Before this work the project had no between-lineage DMR set called on 1000 bp windows: every
between-lineage set used 100 bp and every 1000 bp set was within-lineage, so comparison design and
MEDIPS window size were perfectly confounded. Glyphosate breaks that confound inside one compound.

| study | design | window | generations | sets |
| --- | --- | --- | --- | --- |
| Kubsad et al. 2019 (GSE118557) | between lineage | 100 bp | F1, F2, F3 | 3 |
| Ben Maamar et al. 2021 (GSE152678), Suppl. Table S2 | between lineage | 1000 bp | F3 | 1 |
| Ben Maamar et al. 2021, Suppl. Tables S3-S6 | within lineage | 1000 bp | F3 | 4 |

Ben Maamar S2 and S3-S6 are the same study, the same males and the same 1000 bp windows, so design
is the only thing that differs between them.

## Result

Artifact-prone union = TRF + simple repeats + low complexity + satellites. 1,000 matched permutations.

| set | design | window | genome-wide | testable | + coverage |
| --- | --- | --- | --- | --- | --- |
| Kubsad F1 | between | 100 | 4.75 | 1.75 | 1.29 |
| Kubsad F2 | between | 100 | 2.55 | 1.12 | 0.99 |
| Kubsad F3 | between | 100 | 4.49 | 1.49 | 1.29 |
| Ben Maamar S2 lineage | between | 1000 | 2.23 | 1.50 | 1.14 |
| Ben Maamar S3 prostate | within | 1000 | 1.34 | 1.36 | 1.62 |
| Ben Maamar S4 kidney | within | 1000 | 1.18 | 0.72 | 0.86 |
| Ben Maamar S5 obesity | within | 1000 | 1.03 | 0.75 | 0.92 |
| Ben Maamar S6 multiple | within | 1000 | 2.55 | 2.23 | 1.50 |

1. Design does not explain the enrichment. At a fixed 1000 bp window, genome-wide, the
between-lineage set gives 2.23 while the within-lineage sets span 1.03 to 2.55: a within-lineage
comparison in the same animals exceeds the between-lineage one. The project's main hypothesis fails
its own stated refutation condition, that enrichment is "equally strong within a lineage".

2. Every between-lineage set collapses once the background is restricted: 1.29, 0.99, 1.29 and 1.14,
across three generations and both window sizes.

3. The apparent window-size effect is also detection bias. Genome-wide, between-lineage gives
4.49-4.75 at 100 bp against 2.23 at 1000 bp. After coverage matching: 1.29 and 1.29 against 1.14.
The gap was a property of how much of the genome each resolution could test, not of the data.

4. What survives is within-lineage and disease-specific, and it does not replicate across compounds.
Prostate 1.62 and multiple disease 1.50 survive here. Kidney, reported as the residual that
reproduces across atrazine (1.70) and methoxychlor (1.76), is 0.86 in glyphosate. The two diseases
that survive here are the two that died in methoxychlor (0.96 and 1.08). So the answer to "is the
pattern consistent across exposures" is no.

## Testable universes

MEDIPS minRowSum rule, realigned reads, counted on the window grid of each source paper.

| study | window | libraries | testable windows | % of canonical genome |
| --- | --- | --- | --- | --- |
| Nilsson 2020 (methoxychlor, for validation) | 1000 bp | 10 | 440,280 | 15.83 |
| Ben Maamar 2021 | 1000 bp | 10 | 493,091 | 17.72 |
| Kubsad 2019 | 100 bp | 12 | 718,134 | 2.58 |

The first two reproduce the committed summaries byte for byte. The Kubsad 100 bp universe is new:
its 1000 bp counts cannot be reused, because window size alone changes what is testable several fold.

## Method notes

dmr_escape_v2.py restores --universe, --min-univ and --coverage, which the committed
scripts/dmr_escape.py does not accept although scripts/11_run_testable.sh passes all three
(collect_for_github.sh stages dmr_escape.py with cp -n, which shadowed the newer copy).

The background definition was fixed empirically, not guessed: scripts/grid_match.sh ran 18 variants
against the published methoxychlor values. The match is uniform candidate draws, testable-fraction
quintile matching, and mean coverage over testable bp.

Validation against the four published methoxychlor sets, all eight numbers within 0.03
(mean deviation 0.011, inside Monte Carlo noise at 1,000 permutations):

| set | mine testable | published | mine + coverage | published |
| --- | --- | --- | --- | --- |
| S2 prostate | 0.95 | 0.92 | 0.98 | 0.96 |
| S3 kidney | 1.68 | 1.68 | 1.78 | 1.76 |
| S4 obesity | 1.43 | 1.42 | 1.53 | 1.53 |
| S5 multiple | 1.03 | 1.03 | 1.09 | 1.08 |

## Data defects found

- Ben Maamar Suppl. Table S3: DMR19:29999001 has its stop coordinate printed as 3.00E+07;
  recomputed as start + length - 1 = 30000000. Tables S7 and S11 (DHRs) hold three more.
- Kubsad Suppl. Table S5: the paper's text states 174 F2 DMRs; the published table contains 172
  rows, with no unparsed lines.
- Kubsad Suppl. Table S4 contains DMRMT:1, chrMT 1-16300 with 4 significant windows: the entire
  mitochondrial genome called as one transgenerational DMR. mtDNA sits at hundreds of copies per
  cell, so window counts there track copy number, not methylation. Dropped as non-canonical.
- Kubsad Suppl. Tables S4-S6 are called "Supplemental Figures S4-S6" in the running text.
  Suppl. Tables S1-S3 are animal pathology, not DMRs.

## Limitations

- Kubsad fold estimates are stable across 200 and 1,000 permutations (<= 0.05 difference), but
  p-values are approximate: 84% of tested DMRs had fewer than 200 distinct matched background
  regions available in a 2.58% testable genome, so the null sets are not independent.
- Only 61-79% of Kubsad DMRs overlap the testable universe estimated from 12 libraries, so that
  universe is smaller than the one the published analysis used.
- H1 (GD18 germline escape) was not re-tested for these sets.
- Testable universes come from library subsets, not every library of each study.

## Files

data/dmrs/        8 extracted DMR tables, rn6, 1-based inclusive
scripts/          the two PDF extractors, dmr_escape_v2.py, 08c_count_only.sh, run and grid scripts
results/          genome-wide enrichment per set, plus comparison_table.tsv and heatmap
robustness/       testable and coverage-matched runs; VALID2_* = methoxychlor validation;
                  CHK200_* = Kubsad 200-permutation stability check
results_medip/    testable-window summaries
metadata/         studies.tsv for all 29 sets in the project
logs/             QC log lines for data/qc_logs/qc_log

## Reproduce

python3 scripts/extract_benmaamar2021.py <Ben Maamar suppl dir> data/dmrs
python3 scripts/extract_kubsad2019.py <Kubsad suppl pdf> data/dmrs
sbatch scripts/run_glyphosate.sh                 # genome-wide, Ben Maamar
sbatch scripts/run_kubsad.sh                     # genome-wide, Kubsad
sbatch --array=1-12 scripts/08c_count_only.sh    # Kubsad counts at 100 bp
sbatch scripts/rerun_fixed.sh                    # validation + Ben Maamar restricted
sbatch scripts/run_kubsad_testable.sh            # Kubsad restricted
