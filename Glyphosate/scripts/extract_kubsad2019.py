#!/usr/bin/env python3
"""
Extract DMR tables from Kubsad et al. 2019 (Sci Rep 9:6372, glyphosate generational toxicology,
GSE118557) supplementary PDF into TSV. 100 bp windows, edgeR p<1e-06, assembly Rnor 6.0 (rn6),
glyphosate lineage vs control lineage (BETWEEN lineages) for three generations:
  Supplemental Table S4 = F1 (264 DMRs), S5 = F2 (172 in the table; the paper text says 174), S6 = F3 (378)
The paper's running text calls these "Supplemental Figures S4-S6"; in the PDF they are Tables S4-S6.
Supplemental Tables S1-S3 are animal pathology, not DMRs.

Layout differs from Nilsson 2020 / Ben Maamar 2021: there is NO Stop column (stop = start + length - 1)
and the effect column is an Exp/Con ratio, not a log2 fold change. log2 of the ratio is written to
max_log2fc for comparability (NaN where the ratio is 0). Chromosome MT is kept in the TSV but is
dropped later by dmr_escape.py, which restricts to chr1-20, X, Y.

Usage: python3 extract_kubsad2019.py <suppl.pdf> <outdir>
Requires: pdftotext (poppler) and pandas.
"""
import re, sys, os, subprocess
import numpy as np, pandas as pd

pat = re.compile(
    r'^DMR(\S+?):(\d+)\s+(\S+)\s+(\d+)\s+(\d+)\s+(\d+)\s+([0-9.]+E[-+]?\d+)\s+'
    r'([0-9.]+)\s+(\d+)\s+([0-9.]+)\s*(.*)$')
SETS = [("S4", "Kubsad2019_F1", 264, 28, 32), ("S5", "Kubsad2019_F2", 172, 33, 35),
        ("S6", "Kubsad2019_F3", 378, 36, 41)]
pdf, outdir = sys.argv[1], sys.argv[2]
os.makedirs(outdir, exist_ok=True)
fails = 0

for tbl, set_id, n_expected, p0, p1 in SETS:
    txt = subprocess.run(["pdftotext", "-layout", "-f", str(p0), "-l", str(p1), pdf, "-"],
                         capture_output=True, text=True).stdout
    rows, bad, n = [], [], 0
    for line in txt.splitlines():
        s = line.strip()
        if not s.startswith("DMR") or ":" not in s.split()[0]:
            continue
        n += 1
        m = pat.match(s)
        (rows.append(m.groups()) if m else bad.append(s))
    df = pd.DataFrame(rows, columns=["name_chr", "name_pos", "chr", "start", "length",
                                     "n_sig_windows", "min_p", "exp_con_ratio", "cpg_num",
                                     "cpg_density_pct", "gene_annotation_and_category"])
    name_ok = (df.name_chr == df.chr) & (df.name_pos == df.start)
    df["name"] = "DMR" + df.name_chr + ":" + df.name_pos
    for c in ["start", "length", "n_sig_windows", "cpg_num"]:
        df[c] = df[c].astype(np.int64)
    df["stop"] = df["start"] + df["length"] - 1
    df["gene_annotation_and_category"] = (df["gene_annotation_and_category"]
                                          .str.replace(r"\s+", " ", regex=True).str.strip()
                                          .replace("", pd.NA))
    # CpG density glued to a gene name starting with a digit, as in Nilsson 2020
    glued = 0
    for i in df.index:
        d = df.at[i, "cpg_density_pct"]
        calc = df.at[i, "cpg_num"] / df.at[i, "length"] * 100
        k = 0
        while abs(float(d[:len(d) - k]) - calc) > 0.006 and k < len(d.split(".")[-1]) - 1:
            k += 1
        if k and abs(float(d[:len(d) - k]) - calc) <= 0.006:
            tail = df.at[i, "gene_annotation_and_category"]
            df.at[i, "gene_annotation_and_category"] = d[len(d) - k:] + ("" if pd.isna(tail) else tail)
            df.at[i, "cpg_density_pct"] = d[:len(d) - k]
            glued += 1
    for c in ["min_p", "exp_con_ratio", "cpg_density_pct"]:
        df[c] = df[c].astype(float)
    with np.errstate(divide="ignore", invalid="ignore"):
        df["max_log2fc"] = np.where(df.exp_con_ratio > 0, np.log2(df.exp_con_ratio.where(df.exp_con_ratio > 0)), np.nan)
    df["chr"] = "chr" + df.chr
    out = df[["name", "chr", "start", "stop", "length", "n_sig_windows", "min_p", "max_log2fc",
              "cpg_num", "cpg_density_pct", "gene_annotation_and_category", "exp_con_ratio"]]
    p = os.path.join(outdir, f"{set_id}_DMRs.tsv")
    out.to_csv(p, sep="\t", index=False)

    dens_diff = (out.cpg_num / out.length * 100 - out.cpg_density_pct).abs().max()
    grid = out.start.mod(100).value_counts().to_dict()
    noncanon = sorted(set(out.chr) - {f"chr{i}" for i in range(1, 21)} - {"chrX", "chrY"})
    ok = len(out) == n_expected and not bad and (~name_ok).sum() == 0 and not out.name.duplicated().any()
    fails += 0 if ok else 1
    print(f"== {tbl} -> {set_id}: DMR lines {n}, parsed {len(out)}, expected {n_expected}, "
          f"unparsed {len(bad)}, name mismatch {(~name_ok).sum()}, dup {out.name.duplicated().sum()}  "
          f"[{'PASS' if ok else 'CHECK'}]")
    for b in bad[:6]:
        print("   UNPARSED:", b[:140])
    print(f"   density/gene split repaired {glued} | density check max diff {dens_diff:.4f}")
    print(f"   start mod 100: {grid} | lengths all multiples of 100: {bool((out.length % 100 == 0).all())}")
    print(f"   length median {int(out.length.median())}, max {int(out.length.max())} | "
          f"multi-window {(out.n_sig_windows >= 2).sum()} | non-canonical chr {noncanon}")
    print(f"   max p {out.min_p.max():.2e} -> {p}")
sys.exit(1 if fails else 0)
