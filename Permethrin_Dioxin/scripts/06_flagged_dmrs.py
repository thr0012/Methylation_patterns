#!/usr/bin/env python3
"""
Step 6: list the DMRs that sit in artifact-prone sequence: the "Artifact-prone (union)" track of dmr_escape.py
= RepeatMasker Satellite + Simple_repeat + Low_complexity + TRF tandem repeats (simpleRepeat).

Two levels per DMR:
  core     the artifact-prone track covers >= 50% of the DMR bp  (robustness run, --min-overlap 0.5)
  partial  it covers >= 10% but < 50%                             (main run only)

Gene, p-value and fold change come from the original DMR table, joined by DMR name.

Usage: python3 06_flagged_dmrs.py [results] [robustness/overlap50] [data] [out_dir]
       defaults: results  robustness/overlap50  data  results/flagged_dmrs

Writes to out_dir:
  <set>_flagged.tsv     every flagged DMR of that set (core first, then partial), with gene and repeat types
  all_flagged.tsv       all sets together
  summary.tsv           per set: DMRs, core, partial, % flagged, genes among the core DMRs
"""
import glob
import os
import sys

import pandas as pd

main_dir = sys.argv[1] if len(sys.argv) > 1 else "results"
rob_dir = sys.argv[2] if len(sys.argv) > 2 else "robustness/overlap50"
data_dir = sys.argv[3] if len(sys.argv) > 3 else "data"
out_dir = sys.argv[4] if len(sys.argv) > 4 else "results/flagged_dmrs"
os.makedirs(out_dir, exist_ok=True)

# result folder name -> original DMR table (same mapping as run_easley.sh)
TABLES = {"Dioxin_between": "Dioxin/Betn_Dioxin/Beck2022_Dioxin_F3_DMRs.tsv",
          "Permethrin_between": "Permethrin/Betn_Permethrin/Beck2022_Permethrin_F3_DMRs.tsv"}
for d in ("prostate", "kidney", "obesity", "testis"):
    TABLES[f"Dioxin_{d}"] = f"Dioxin/Within_Dioxin/BenMaamar2021_Dioxin_F3_{d}_DMRs.tsv"
for d in ("prostate", "kidney", "testis", "multiple"):
    TABLES[f"Permethrin_{d}"] = f"Permethrin/Within_Permethrin/Thorson2020_Permethrin_F3_{d}_DMRs.tsv"

UNION = "hit: Artifact-prone (union)"
TYPES = {"hit: Tandem repeat (TRF)": "TRF", "hit: rmsk: Simple_repeat": "Simple_repeat",
         "hit: rmsk: Low_complexity": "Low_complexity", "hit: rmsk: Satellite": "Satellite"}
ORDER = ["between", "prostate", "kidney", "obesity", "testis", "multiple"]


def types(row, cols):
    return ",".join(lab for c, lab in TYPES.items() if c in cols and row[c]) or "-"


def as_bool(s):
    return s.astype(str).str.lower().eq("true")


all_rows, summary = [], []
sets = sorted({os.path.basename(os.path.dirname(p)) for p in glob.glob(f"{main_dir}/*/*/dmrs_annotated.tsv")},
              key=lambda s: (s.split("_")[0], ORDER.index(s.split("_", 1)[1]) if s.split("_", 1)[1] in ORDER else 99))
for s in sets:
    expo = s.split("_")[0]
    m = pd.read_csv(f"{main_dir}/{expo}/{s}/dmrs_annotated.tsv", sep="\t")
    rpath = f"{rob_dir}/{expo}/{s}/dmrs_annotated.tsv"
    if not os.path.exists(rpath):
        print(f"skipping {s}: no robustness result at {rpath}")
        continue
    r = pd.read_csv(rpath, sep="\t")
    for df in (m, r):
        for c in [UNION, *TYPES]:
            if c in df:
                df[c] = as_bool(df[c])
    orig = pd.read_csv(os.path.join(data_dir, TABLES[s]), sep="\t")
    keep = [c for c in ("name", "min_p", "max_lfc", "cpg_num", "gene", "gene_category") if c in orig]

    d = m[["name", "chr", "start", "end", "cpg_per_100bp", UNION, *[c for c in TYPES if c in m]]].copy()
    d["types_10"] = d.apply(types, axis=1, cols=d.columns)
    rr = r.set_index("name")
    d["core"] = d["name"].map(rr[UNION]).fillna(False).astype(bool)
    d["types_50"] = d["name"].map(rr.apply(types, axis=1, cols=rr.columns))
    d["level"] = d["core"].map({True: "core (>=50%)", False: "partial (10-50%)"})
    f = d[d[UNION]].merge(orig[keep], on="name", how="left")
    f["start"] = f["start"] + 1  # back to the paper's 1-based start
    f.insert(0, "set", s)
    f["gene"] = f["gene"].fillna("") if "gene" in f else ""
    f = f.sort_values(["core", "min_p"], ascending=[False, True])
    cols = ["set", "level", "name", "chr", "start", "end", "cpg_num", "cpg_per_100bp", "min_p", "max_lfc",
            "gene", "gene_category", "types_50", "types_10"]
    f = f[[c for c in cols if c in f]]
    f.to_csv(f"{out_dir}/{s}_flagged.tsv", sep="\t", index=False)
    all_rows.append(f)

    core = f[f["level"].str.startswith("core")]
    genes = sorted({g for x in core["gene"] for g in str(x).split(";") if g and g != "nan"})
    summary.append({"set": s, "n_dmrs": len(m), "flagged_core_50": len(core),
                    "flagged_partial_10_50": len(f) - len(core),
                    "pct_flagged_any": round(100 * len(f) / len(m), 1),
                    "pct_core": round(100 * len(core) / len(m), 1),
                    "core_with_gene": int((core["gene"].astype(str).str.len() > 0).sum()),
                    "core_genes": ";".join(genes)})

pd.concat(all_rows).to_csv(f"{out_dir}/all_flagged.tsv", sep="\t", index=False)
sm = pd.DataFrame(summary)
sm.to_csv(f"{out_dir}/summary.tsv", sep="\t", index=False)
print(sm.drop(columns="core_genes").to_string(index=False))
print(f"\nwrote {out_dir}/<set>_flagged.tsv, all_flagged.tsv, summary.tsv")
