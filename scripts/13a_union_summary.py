#!/usr/bin/env python3
"""
Step 13a: one table with the artifact-prone (union) enrichment of every DMR set under the three backgrounds.

Finds every robustness/<set_id>_testfrac folder and reads
  results/<set_id>/enrichment.tsv                 genome-wide background
  robustness/<set_id>_testfrac/enrichment.tsv      testable-fraction matched
  robustness/<set_id>_testfrac_cov/enrichment.tsv  testable-fraction + coverage matched
Optional metadata/studies.tsv adds compound, design and window_bp columns.

Usage (from the repository root): python3 scripts/13a_union_summary.py > robustness/union_summary.tsv
Then:                              python3 scripts/13_fold_by_background_figure.py robustness/union_summary.tsv robustness/fold_by_background.png
"""
import glob
import json
import os
import sys

import pandas as pd

rows = []
for d in sorted(glob.glob("robustness/*_testfrac")):
    s = os.path.basename(d)[: -len("_testfrac")]
    for bg, p in [("genome", f"results/{s}"), ("testfrac", d), ("testfrac_cov", d + "_cov")]:
        f = os.path.join(p, "enrichment.tsv")
        if not os.path.exists(f):
            rows.append({"set": s, "background": bg}); continue
        e = pd.read_csv(f, sep="\t")
        u = e[e.feature.str.contains("union")].iloc[0]
        rep = os.path.join(p, "report.json")
        rep = json.load(open(rep)) if os.path.exists(rep) else {}
        rows.append({"set": s, "background": bg, "n_dmrs": rep.get("n_dmrs_tested", rep.get("n_dmrs")),
                     "observed": round(u.observed, 3), "null": round(u.null_mean, 3),
                     "fold": round(u.fold, 2), "p": u.p_two_sided})
out = pd.DataFrame(rows)
if os.path.exists("metadata/studies.tsv"):
    m = pd.read_csv("metadata/studies.tsv", sep="\t", dtype=str)[["set_id", "compound", "design", "window_bp"]]
    out = out.merge(m.rename(columns={"set_id": "set"}), on="set", how="left")
missing = out[out.get("fold").isna()] if "fold" in out else out
if len(missing):
    sys.stderr.write("missing runs:\n" + missing[["set", "background"]].to_string(index=False) + "\n")
out.to_csv(sys.stdout, sep="\t", index=False)
