# Claude usage log

A record of how the Claude Code agent (Claude Opus 5.5, in VS Code) was used in this project: what I asked, what the agent did, and which files it created or changed. Add a new dated section for each session.

The agent ran commands on the ASAX login node, submitted PBS jobs on my behalf, edited scripts, and wrote result summaries. All analysis decisions and interpretation remain mine; numbers in the write-ups come from the result files listed below.

---

## Session 1: 2026-11-28

### Requests and what the agent did

| # | My request | What the agent did | Files created or changed |
| --- | --- | --- | --- |
| 1 | Fix error when running `01_check_assembly.py` | Read the PBS error log: the script was submitted with `qsub` and no arguments (`IndexError` on `sys.argv`). Ran it correctly on one gd18 and one sperm `.cov` file; both on rn6. | none |
| 2 | Make 01 save its findings | Added a per-file report and an appended `summary.tsv`, plus a usage message when run without arguments. Ran it on all 8 methylation files: all on rn6. | `Scripts/01_check_assembly.py`; `results/assembly_check/` |
| 3 | Check whether `02_check_dmrs.py` is correct | Ran it on all 10 DMR tables (all 1-based, all on rn6). Fixed a DMR length off by 1 bp, made `.tsv` reading tab-separated, added a usage message. Also tested `03_check_dmr_assembly.py` on one table. | `Scripts/02_check_dmrs.py` |
| 4 | Add saving to 02 and 03 | Added per-table reports, `summary.tsv` and a `--out DIR` option to both; updated outdated McBirney text in 03. Ran 02 on all 10 tables. | `Scripts/02_check_dmrs.py`, `Scripts/03_check_dmr_assembly.py`; `results/dmr_table_check/` |
| 5 | Has 03 been run? / Can `run_easley.sh` replace 03, 04 and dmr_escape? | Confirmed 03 had not been run on all tables. Explained the modes of `run_easley.sh` (check, within, between, compare, all) and recommended submitting them separately. | none |
| 6 | Submit the jobs | First submission was rejected (24 GB exceeds the default 16 GB queue). Found the ASAX queue limits and resubmitted to `-q large`: jobs 129167 (check), 129168 (within), 129169 (between). Added `-q large` to the usage comments. | `Scripts/run_easley.sh` (comments) |
| 7 | How long will the jobs take? / Is 129167 complete? | Monitored the jobs. Check finished in 6 min: all 10 DMR tables on rn6 (97.7-99.2% exact CpG match). Within took 11 min, between 14 min, all exit status 0. | `results/dmr_assembly_check/`, `results/Dioxin/`, `results/Permethrin/` |
| 8 | What next? | Ran `run_easley.sh compare` directly (seconds). Checked the heatmaps rendered. Summarised the main findings. | `results/<Exposure>/comparison_heatmap.png`, `comparison_table.tsv` |
| 9 | Set up the robustness run | Added `MIN_OVERLAP` and a `robustfig` mode to `run_easley.sh`. Rewrote `05_robustness_figure.py` for the dioxin and permethrin sets (it was hardcoded for McBirney). Validated the figure colours for colour-blind readers. Submitted jobs 129171 and 129172 with 50% overlap, then made the figures. | `Scripts/run_easley.sh`, `Scripts/05_robustness_figure.py`; `robustness/overlap50/` |
| 10 | Write up the results and list the flagged DMRs | Wrote `06_flagged_dmrs.py` (joins repeat hits to genes from the original tables). Wrote a methods and results summary as an online doc (private, in my claude.ai account) with the four figures embedded. | `Scripts/06_flagged_dmrs.py`; `results/flagged_dmrs/`; online doc |
| 11 | Copy the summary as `.md` | Saved the write-up locally, with figure links pointing to the PNGs in this folder. | `DMR_repeat_enrichment_summary.md` |
| 12 | Keep a record of how the agent is used | Created this log. | `CLAUDE_USAGE_LOG.md` |

### PBS jobs submitted by the agent

| Job ID | Mode | Queue, resources | Run time | Exit |
| --- | --- | --- | --- | --- |
| 129167 | check (03 on 10 tables) | large, 24 GB | 6 min | 0 |
| 129168 | within (8 sets) | large, 24 GB | 11 min | 0 |
| 129169 | between (2 sets) | large, 96 GB | 14 min | 0 |
| 129171 | within, 50% overlap | large, 24 GB | 11 min | 0 |
| 129172 | between, 50% overlap | large, 96 GB | 15 min | 0 |

Job 129154 (my own submission of `01_check_assembly.py` without arguments) failed before this session's fixes.

### Errors the agent made and corrected

- **Figure axis:** the first robustness figure clipped a 79x value at the panel edge; the x-axis was widened to 100x.
- **Write-up numbers:** the first draft gave 1,214 core flagged DMRs (correct: 727) and said Stk10 recurred in 3 sets (correct: 5). Both were caught by re-checking against the result files and fixed before the doc was finished.
- **Description of the artifact-prone union:** first described as including assembly gaps; corrected to Satellite + Simple_repeat + Low_complexity + TRF after reading `dmr_escape.py`.

### Things the agent noted for later

- ASAX queues: small 4 GB, medium 16 GB, large 120 GB; jobs over 16 GB need `-q large`.
- `summary.tsv` files append a row per run; delete them before re-running a batch to avoid duplicates.
- Gene columns are not comparable across papers (Beck 2022 names a gene for every DMR; Ben Maamar 2021 and Thorson 2020 only when one overlaps).
- Not yet done: rerun with `NPERM=10000` for p below 0.002; mappability or bisulfite checks of core flagged DMRs.

---

## Session 2: 2026-12-01

### Requests and what the agent did

| # | My request | What the agent did | Files created or changed |
| --- | --- | --- | --- |
| 1 | The new folder is not pushed to github.com/thr0012/Methylation_patterns | Found the cause: `Permethrin_Dioxin/` in the clone was empty (git does not track empty folders) and `finalcoll/` is not a git repository. Copied the work into `Permethrin_Dioxin/` using the Glyphosate layout, leaving out the large `gd18_meth_distributions.npz` files (up to 78 MB) and the publishers' PDFs/ZIPs. Committed on a new branch `permethrin-dioxin` and pushed over SSH (HTTPS had no stored login). Switched the clone's `origin` to the SSH address. | `Methylation_patterns/Permethrin_Dioxin/` (184 files, 36 MB): `README.md` (the write-up, paths adjusted), `scripts/`, `data/dmrs/`, `results/`, `robustness/`, `logs/`, `CLAUDE_USAGE_LOG.md` |
| 2 | Remove Claude as co-author on GitHub | Rewrote the two branch commits without the `Co-Authored-By: Claude` line and force-pushed the branch. PR #2 had already merged the old commits into `main`, so the folder page still showed "and claude"; added this follow-up commit (no co-author) so the page shows only my account. The old commits remain in `main`'s history. | `README.md` (date line), this log |

### Notes

- The branch was merged into `main` through PR #2 (old commits) and PR #3 (cleaned commits).
- `scripts/run_easley.sh` in the repo still points at the `finalcoll/` paths and folder layout.
