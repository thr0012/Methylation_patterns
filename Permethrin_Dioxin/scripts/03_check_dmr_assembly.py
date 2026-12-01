#!/usr/bin/env python3
"""
Step 2d: is a DMR table on rn6?

The DMR tables report the number of CpGs in each DMR ("cpg_num"). If the coordinates are
on rn6, counting CpGs in the rn6 sequence over the same interval should reproduce that number
(exactly or almost). If they are on rn5, counts will not match.

Usage: python3 03_check_dmr_assembly.py data/Dioxin/Within_Dioxin/<table>.tsv ref/genome/rn6.fa.gz
       add  --out DIR  to change where findings are saved (default: results/dmr_assembly_check)

Findings are saved to the output folder:
  <table name>.txt   full report (same as the screen output)
  summary.tsv        one row per run (appended), for comparing tables
"""
import gzip
import os
import sys

import numpy as np
import pandas as pd

args = sys.argv[1:]
out_dir = "results/dmr_assembly_check"
if "--out" in args:
    i = args.index("--out")
    out_dir = args[i + 1]
    del args[i:i + 2]
sys.argv = sys.argv[:1] + args
if len(sys.argv) < 3:
    sys.exit(__doc__)
tsv, fasta = sys.argv[1], sys.argv[2]

# save everything printed to a report file as well as the screen
os.makedirs(out_dir, exist_ok=True)
table = os.path.basename(tsv)
for ext in (".gz", ".tsv", ".csv", ".txt", ".xlsx", ".xls"):
    table = table[:-len(ext)] if table.endswith(ext) else table
report_path = os.path.join(out_dir, f"{table}.txt")
report = open(report_path, "w")
_print = print
def print(*args, **kw):
    _print(*args, **kw)
    kw.pop("file", None)
    _print(*args, file=report, **kw)

def save_summary(row):
    """append one row (dict) to <out_dir>/summary.tsv; header written on first use"""
    path = os.path.join(out_dir, "summary.tsv")
    new = not os.path.exists(path)
    with open(path, "a") as fh:
        if new:
            fh.write("\t".join(row) + "\n")
        fh.write("\t".join(str(v) for v in row.values()) + "\n")
    report.close()
    _print(f"\nSaved: {report_path}\n       {path} (row appended)")

print(f"TABLE: {tsv}")
print(f"FASTA: {fasta}")
d = pd.read_csv(tsv, sep="\t")
need = set(d["chr"])
print(f"{len(d)} DMRs on {len(need)} chromosomes; reading those chromosomes from {fasta} ...")

seqs, name, chunks = {}, None, []
def keep(n, ch):
    if n in need:
        seqs[n] = "".join(ch).upper()
with gzip.open(fasta, "rt") as fh:
    for line in fh:
        if line.startswith(">"):
            keep(name, chunks)
            name, chunks = line[1:].split()[0], []
            if len(seqs) == len(need):
                break
        elif name in need:
            chunks.append(line.strip())
keep(name, chunks)
print("missing chromosomes in FASTA:", sorted(need - set(seqs)) or "none")

def count(c, s0, e0):  # CpGs whose C lies in [s0, e0), 0-based
    s = seqs.get(c)
    return np.nan if s is None or e0 >= len(s) else s[s0:e0 + 1].count("CG")

res = {}
for label, off in [("as given (1-based start)", -1), ("shifted +1", 0), ("shifted -1", -2)]:
    got = np.array([count(c, st + off, st + off + L) for c, st, L in zip(d["chr"], d["start"], d["length"])], float)
    ok = ~np.isnan(got)
    diff = np.abs(got[ok] - d["cpg_num"].to_numpy()[ok])
    r = np.corrcoef(got[ok], d["cpg_num"].to_numpy()[ok])[0, 1]
    res[label] = (got, 100 * np.mean(diff == 0), 100 * np.mean(diff <= 1), r)
    print(f"{label:26s} exact match {100*np.mean(diff == 0):5.1f}%   within 1 CpG {100*np.mean(diff <= 1):5.1f}%   r = {r:.3f}")

got = res["as given (1-based start)"][0]
ok = ~np.isnan(got)
diff = np.abs(got[ok] - d["cpg_num"].to_numpy()[ok])
if np.mean(diff <= 1) > 0.9:
    verdict = "rn6"
    print("\n=> Coordinates are on rn6. Use the table as is.")
elif np.corrcoef(got[ok], d["cpg_num"].to_numpy()[ok])[0, 1] < 0.3:
    verdict = "not_rn6"
    print("\n=> Counts do not match rn6: probably rn5. LiftOver rn5 -> rn6 needed.")
else:
    verdict = "partial"
    print("\n=> Partial match. Send me this output.")
    bad = d[ok][diff > 1].head(5).assign(rn6_count=got[ok][diff > 1][:5])
    print(bad[["name", "chr", "start", "length", "cpg_num", "rn6_count"]].to_string(index=False))

row = {"table": os.path.basename(tsv), "n_dmrs": len(d), "n_counted": int(ok.sum())}
for label, key in [("as given (1-based start)", "given"), ("shifted +1", "plus1"), ("shifted -1", "minus1")]:
    _, exact, within1, r = res[label]
    row.update({f"{key}_pct_exact": round(exact, 2), f"{key}_pct_within1": round(within1, 2), f"{key}_r": round(r, 4)})
row["verdict"] = verdict
save_summary(row)
