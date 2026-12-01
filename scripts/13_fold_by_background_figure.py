#!/usr/bin/env python3
"""
Step 13: figure of artifact-prone repeat enrichment under three backgrounds (genome-wide, testable fraction,
testable fraction + coverage), one row per DMR set, from robustness/union_summary.tsv.

Usage: python3 13_fold_by_background_figure.py robustness/union_summary.tsv robustness/fold_by_background.png
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

src, out = sys.argv[1], sys.argv[2]
d = pd.read_csv(src, sep="\t")
d = d[d.fold.notna()]
order = ["genome", "testfrac", "testfrac_cov"]
labels = {"genome": "Genome-wide", "testfrac": "Testable fraction", "testfrac_cov": "Testable + coverage"}
alpha = {"genome": 0.3, "testfrac": 0.6, "testfrac_cov": 1.0}
last = d[d.background == "testfrac_cov"].set_index("set").fold
sets = list(last.sort_values(ascending=False).index)

fig, ax = plt.subplots(figsize=(7.5, 0.55 * len(sets) + 1.6))
for i, s in enumerate(sets):
    g = d[d.set == s].set_index("background")
    ax.plot([g.fold.min(), g.fold.max()], [i, i], color="0.75", lw=2, zorder=1)
    for b in order:
        if b in g.index:
            ax.scatter(g.loc[b, "fold"], i, s=60, color="#2a6fdb", alpha=alpha[b], zorder=2,
                       label=labels[b] if i == 0 else None)
    ax.text(g.fold.max() + 0.12, i, f"{last[s]:.2f}x", va="center", fontsize=9)
ax.axvline(1, color="0.4", ls="--", lw=1)
ax.set_yticks(range(len(sets)), [s.replace("_", " ") for s in sets])
ax.invert_yaxis()
ax.set_xlabel("Fold enrichment in artifact-prone repeats (DMRs / matched background)")
ax.set_xlim(0, max(d.fold.max() + 0.8, 2))
ax.spines[["top", "right"]].set_visible(False)
if ax.get_legend_handles_labels()[0]:
    ax.legend(frameon=False, ncol=3, loc="lower center", bbox_to_anchor=(0.5, 1.0), fontsize=9)
ax.set_title("Label: fold under testable + coverage matching", fontsize=9, loc="right", pad=24, color="0.4")
fig.tight_layout()
fig.savefig(out, dpi=200)
print("saved", out)
