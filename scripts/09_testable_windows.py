#!/usr/bin/env python3
"""
Step 9: testable MEDIPS windows from per-sample fragment counts.

Skinner pipeline (dataNames.R): minRowSum = 10 x number of samples with data; a window enters edgeR only if the
sum of counts over samples reaches it. Here: testable = sum >= 10 x n_samples, on the WIN bp grid (100 for McBirney, 1000 for Thorson).

Outputs (in OUT):
  testable_windows.bed.gz   merged testable intervals (the universe for the background)
  window_mean_count.bg.gz   mean fragments per sample in each testable 100 bp window (coverage for matching)
  summary.tsv               per-sample totals, % genome testable, coverage distribution

Usage: python3 09_testable_windows.py /scratch/$USER/medip results_medip            (McBirney, 100 bp)
       python3 09_testable_windows.py /scratch/$USER/medip_thorson results_medip_thorson 1000
"""
import glob
import gzip
import os
import sys

import numpy as np
import pandas as pd

S, OUT = sys.argv[1], sys.argv[2]
WIN = int(sys.argv[3]) if len(sys.argv) > 3 else 100
os.makedirs(OUT, exist_ok=True)
win = pd.read_csv(os.path.join(S, f"windows{WIN}.bed"), sep="\t", header=None, names=["chr", "start", "end"],
                  dtype={"chr": str, "start": np.int64, "end": np.int64})
files = sorted(glob.glob(os.path.join(S, "counts", "*.counts.gz")))
if not files:
    sys.exit("no counts files")
mat = np.zeros((len(win), len(files)), dtype=np.int32)
rows = []
for j, f in enumerate(files):
    c = np.loadtxt(f, dtype=np.int32)
    if c.size != len(win):
        sys.exit(f"{f}: {c.size} windows, expected {len(win)}")
    mat[:, j] = c
    rows.append({"sample": os.path.basename(f).split(".")[0], "fragments_in_windows": int(c.sum()),
                 "windows_with_reads": int((c > 0).sum())})
n = len(files)
tot = mat.sum(axis=1)
test = tot >= 10 * n
mean = tot / n
print(f"{n} samples; testable windows: {test.sum():,} of {len(win):,} ({100*test.mean():.1f}% of canonical genome)")

t = win[test].copy()
t["mean"] = np.round(mean[test], 2)
with gzip.open(os.path.join(OUT, "window_mean_count.bg.gz"), "wt") as fh:
    t.to_csv(fh, sep="\t", header=False, index=False)
# merge adjacent testable windows
brk = (t["chr"].values[1:] != t["chr"].values[:-1]) | (t["start"].values[1:] != t["end"].values[:-1])
gid = np.concatenate(([0], np.cumsum(brk)))
m = t.assign(g=gid).groupby("g").agg(chr=("chr", "first"), start=("start", "min"), end=("end", "max"))
with gzip.open(os.path.join(OUT, "testable_windows.bed.gz"), "wt") as fh:
    m.to_csv(fh, sep="\t", header=False, index=False)
s = pd.DataFrame(rows)
s.loc[len(s)] = {"sample": "ALL", "fragments_in_windows": int(tot.sum()), "windows_with_reads": int((tot > 0).sum())}
s["testable_windows"] = int(test.sum())
s["pct_genome_testable"] = round(100 * test.mean(), 2)
q = np.percentile(mean[test], [10, 50, 90]) if test.any() else [np.nan] * 3
s["testable_mean_count_p10_p50_p90"] = ",".join(f"{x:.1f}" for x in q)
s.to_csv(os.path.join(OUT, "summary.tsv"), sep="\t", index=False)
print(s.to_string(index=False))
