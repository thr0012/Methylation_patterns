#!/usr/bin/env python3
"""
Step 12: Thorson DMRs that fall outside MEDIPS-testable windows in our 10-sample subset.

Question: about 27% of Thorson DMRs sit in 1000 bp windows where the 10 realigned males have fewer than
10 fragments per sample on average. Are these DMRs (a) more often in artifact-prone repeats and
(b) driven by one or two males with many reads (the pattern expected from mapping artifacts)?
Each DMR group is compared with genomic windows of the same testable status and similar read totals,
because low-coverage windows may be repeat-rich in general.

Per DMR (summed over its 1000 bp windows):
  total        fragments over the 10 samples
  top_share    fraction of the total coming from the single highest sample (even spread = 0.1)
  n_zero       samples with no fragment
  artifact     artifact-prone repeat (TRF, Simple_repeat, Low_complexity, Satellite) covers >= 10% of bp

Usage (from thorson_study):
  python3 12_check_untestable_dmrs.py /scratch/$USER/medip_thorson data results_medip_thorson/untestable_check
"""
import glob
import gzip
import os
import sys

import numpy as np
import pandas as pd

S, D, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
WIN = 1000
SETS = ["S2_lean", "S3_kidney", "S4_testis", "S5_puberty", "S6_multiple"]
os.makedirs(OUT, exist_ok=True)

# ---- counts matrix on the 1000 bp grid
win = pd.read_csv(os.path.join(S, f"windows{WIN}.bed"), sep="\t", header=None, names=["chr", "start", "end"])
files = sorted(glob.glob(os.path.join(S, "counts", "*.counts.gz")))
mat = np.column_stack([np.loadtxt(f, dtype=np.int32) for f in files])
n = mat.shape[1]
tot = mat.sum(1)
testable = tot >= 10 * n
print(f"{n} samples, {len(win):,} windows, testable {testable.mean():.1%}")

# ---- artifact-prone repeats: merged intervals per chromosome
def rd(path, cols, names):
    return pd.read_csv(path, sep="\t", header=None, usecols=cols, names=names, compression="gzip")
rm = rd(os.path.join(D, "annot", "rmsk.txt.gz"), [5, 6, 7, 11], ["chr", "s", "e", "cls"])
rm = rm[rm.cls.isin(["Simple_repeat", "Low_complexity", "Satellite"])][["chr", "s", "e"]]
trf = rd(os.path.join(D, "annot", "simpleRepeat.txt.gz"), [1, 2, 3], ["chr", "s", "e"])
iv = pd.concat([rm, trf]).sort_values(["chr", "s"])
cov = {}
for c, g in iv.groupby("chr"):
    s, e = g.s.to_numpy(np.int64), g.e.to_numpy(np.int64)
    e = np.maximum.accumulate(e)
    new = np.concatenate(([True], s[1:] > e[:-1]))
    k = np.cumsum(new) - 1
    ms = s[new]
    me = np.zeros(new.sum(), np.int64); np.maximum.at(me, k, e)
    cov[c] = (ms, me, np.concatenate(([0], np.cumsum(me - ms))))

def covered(c, x):
    """bp of artifact-prone repeat in [0, x) on chromosome c (vectorised over x)."""
    if c not in cov:
        return np.zeros_like(x)
    ms, me, cum = cov[c]
    i = np.searchsorted(me, x, side="right")
    out = cum[i].copy()
    part = (i < len(ms))
    j = i[part]
    out[part] += np.clip(x[part] - ms[j], 0, None)
    return out

# repeat fraction for every genomic window
wrep = np.zeros(len(win))
for c, idx in win.groupby("chr").indices.items():
    s, e = win.start.values[idx], win.end.values[idx]
    wrep[idx] = (covered(c, e) - covered(c, s)) / (e - s)
w = pd.DataFrame({"testable": testable, "total": tot, "top_share": mat.max(1) / np.maximum(tot, 1),
                  "n_zero": (mat == 0).sum(1), "artifact": wrep >= 0.1})
w = w[w.total > 0]
row_of = pd.Series(np.arange(len(win)), index=pd.MultiIndex.from_frame(win[["chr", "start"]]))

# ---- DMRs
rows = []
for t in SETS:
    d = pd.read_csv(os.path.join(D, "dmrs", f"Thorson2020_{t}_DMRs.tsv"), sep="\t")
    for _, r in d.iterrows():
        s0, e0 = int(r.start) - 1, int(r.stop)
        starts = np.arange(s0 // WIN * WIN, e0, WIN)
        keys = [(r.chr, x) for x in starts if (r.chr, x) in row_of.index]
        if not keys:
            continue
        k = row_of.loc[keys].to_numpy()
        m = mat[k].sum(0)
        rep = (covered(r.chr, np.array([e0]))[0] - covered(r.chr, np.array([s0]))[0]) / (e0 - s0)
        rows.append({"set": t, "name": r["name"], "chr": r.chr, "start": r.start, "stop": r.stop,
                     "testable": bool(testable[k].any()), "total": int(m.sum()),
                     "top_share": m.max() / max(m.sum(), 1), "n_zero": int((m == 0).sum()),
                     "max_log2fc": r.get("max_log2fc", np.nan), "artifact": rep >= 0.1})
dm = pd.DataFrame(rows)
dm.to_csv(os.path.join(OUT, "dmr_coverage.tsv"), sep="\t", index=False)

# ---- background matched on read total: deciles of the DMR totals within each testable status
def matched_bg(g, bg):
    edges = np.unique(np.quantile(g.total, np.linspace(0, 1, 11)))
    if len(edges) < 2:
        edges = np.array([g.total.min(), g.total.max() + 1])
    gb, bb = np.digitize(g.total, edges[1:-1]), np.digitize(bg.total, edges[1:-1])
    inside = (bg.total >= edges[0]) & (bg.total <= edges[-1])
    wts = pd.Series(gb).value_counts(normalize=True)
    out = {}
    for col in ["artifact", "top_share", "n_zero"]:
        m = bg[inside].groupby(bb[inside])[col].mean()
        ok = [b for b in wts.index if b in m.index]          # bins with background windows
        out[col] = float(sum(wts[b] * m[b] for b in ok) / wts[ok].sum()) if ok else np.nan
    return out

def summary(g, bg, label):
    e = matched_bg(g, bg)
    return {"group": label, "n": len(g),
            "median_total": int(g.total.median()), "median_per_sample": round(g.total.median() / n, 1),
            "artifact_obs": round(g.artifact.mean(), 3), "artifact_bg": round(e["artifact"], 3),
            "top_share_obs": round(g.top_share.mean(), 3), "top_share_bg": round(e["top_share"], 3),
            "n_zero_obs": round(g.n_zero.mean(), 2), "n_zero_bg": round(e["n_zero"], 2)}

bt, bn = w[w.testable], w[~w.testable]
res = []
for t in ["all"] + SETS:
    g = dm if t == "all" else dm[dm.set == t]
    res.append(summary(g[g.testable], bt, f"{t}: testable"))
    res.append(summary(g[~g.testable], bn, f"{t}: NOT testable"))
res = pd.DataFrame(res)
res.to_csv(os.path.join(OUT, "summary.tsv"), sep="\t", index=False)
pd.set_option("display.width", 200)
print("\nobs = DMRs; bg = genomic windows of the same testable status, matched on read total (deciles)")
print(res.to_string(index=False))

# most concentrated untestable DMRs
top = dm[~dm.testable].sort_values("top_share", ascending=False).head(15)
print("\nNot-testable DMRs with reads most concentrated in one male:")
print(top[["set", "name", "total", "top_share", "n_zero", "artifact", "max_log2fc"]].to_string(index=False))
