#!/usr/bin/env python3
"""
Step 5: robustness of the repeat (H2) enrichment to the overlap rule.

The main run counts a DMR as hitting a repeat track when the track covers >= 10% of the DMR bp
(dmr_escape.py --min-overlap 0.1). The robustness run repeats the analysis with >= 50%. If the
enrichment is real (DMRs sit in repeats, not just touch them), the fold should hold or grow at 50%.

Usage: python3 05_robustness_figure.py results/Permethrin robustness/overlap50/Permethrin [out_prefix]
       (both folders hold one sub-folder per DMR set with enrichment.tsv + report.json)

Writes (default prefix: <second folder>/robustness_10vs50):
  <prefix>.png   one panel per DMR set: fold vs matched background at >= 10% (blue) and >= 50% (orange)
  <prefix>.tsv   the numbers behind it: n, observed, null, fold, two-sided p at both thresholds
"""
import glob
import json
import os
import sys

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

if len(sys.argv) < 3:
    sys.exit(__doc__)
d10, d50 = sys.argv[1].rstrip("/"), sys.argv[2].rstrip("/")
prefix = sys.argv[3] if len(sys.argv) > 3 else os.path.join(d50, "robustness_10vs50")

FEATURES = [("Artifact-prone (union)", "Artifact-prone (union)"), ("Tandem repeat (TRF)", "Tandem repeat (TRF)"),
            ("rmsk: Simple_repeat", "Simple repeat"), ("rmsk: Low_complexity", "Low complexity"),
            ("rmsk: Satellite", "Satellite"), ("family: ERVK", "ERVK"), ("rmsk: LINE", "LINE"),
            ("CpG island", "CpG island")]
SUFFIX_ORDER = ["between", "prostate", "kidney", "obesity", "testis", "multiple"]
BLUE, ORANGE, GRAY, INK, MUTED, GRID = "#2a78d6", "#eb6834", "#a9a8a2", "#0b0b0b", "#52514e", "#ecebe6"
LO, HI = 0.1, 100  # x range (fold); values outside are drawn at the edge with their number


def load(root, name):
    e = pd.read_csv(os.path.join(root, name, "enrichment.tsv"), sep="\t")
    e = e[e["test"] == "H2"].set_index("feature")
    rep = json.load(open(os.path.join(root, name, "report.json")))
    return e, rep


def order_key(name):
    suf = name.split("_", 1)[-1]
    return (SUFFIX_ORDER.index(suf) if suf in SUFFIX_ORDER else len(SUFFIX_ORDER), name)


sets10 = {os.path.basename(os.path.dirname(p)) for p in glob.glob(f"{d10}/*/enrichment.tsv")}
sets50 = {os.path.basename(os.path.dirname(p)) for p in glob.glob(f"{d50}/*/enrichment.tsv")}
sets = sorted(sets10 & sets50, key=order_key)
if not sets:
    sys.exit(f"No DMR sets with enrichment.tsv in both {d10} and {d50}")
for s in sorted((sets10 | sets50) - set(sets)):
    print(f"skipping {s}: only in {'the 10% run' if s in sets10 else 'the 50% run'}")
print("Sets:", sets)

# ---- table ----
rows = []
for s in sets:
    (e10, rep), (e50, _) = load(d10, s), load(d50, s)
    for f, lab in FEATURES:
        r = {"set": s, "label": rep.get("label", s), "feature": lab, "n_dmrs": int(e10.loc[f, "n"])}
        for tag, e in (("10", e10), ("50", e50)):
            x = e.loc[f]
            r.update({f"obs_{tag}": x.observed, f"null_{tag}": x.null_mean, f"fold_{tag}": x.fold,
                      f"p_{tag}": x.p_two_sided, f"n_hit_{tag}": int(round(x.observed * x.n))})
        rows.append(r)
tab = pd.DataFrame(rows)
tab.to_csv(prefix + ".tsv", sep="\t", index=False, float_format="%.4g")

# ---- figure: one panel per set, features as rows ----
n = len(sets)
fig, axes = plt.subplots(1, n, figsize=(2.55 * n + 1.9, 5.4), sharey=True)
axes = np.atleast_1d(axes)
for ax, s in zip(axes, sets):
    (e10, rep), (e50, _) = load(d10, s), load(d50, s)
    for i, (f, lab) in enumerate(FEATURES):
        for e, col, dy in ((e10, BLUE, -0.18), (e50, ORANGE, 0.18)):
            x, y = e.loc[f], i + dy
            if x.null_mean > 0:  # null 95% interval, as fold of the null mean
                a, b = x.null_lo95 / x.null_mean, x.null_hi95 / x.null_mean
                ax.hlines(y, max(a, LO), min(b, HI), color=col, alpha=0.22, lw=6, capstyle="round")
            sig = x.p_two_sided < 0.05
            if x.observed == 0 or not np.isfinite(x.fold):
                ax.text(LO * 1.08, y, "0", va="center", ha="left", fontsize=7, color=col)
                continue
            fx = min(max(x.fold, LO), HI)
            # filled = p < 0.05, hollow = not significant (secondary encoding, not colour alone)
            ax.plot(fx, y, "o", ms=7, color=col, mfc=col if sig else "#ffffff", mec=col if not sig else "#ffffff",
                    mew=1.4 if not sig else 1.2, zorder=3)
            if x.fold > HI or x.fold < LO:
                ax.text(fx, y - 0.32, f"{x.fold:.0f}x", ha="center", fontsize=6.5, color=INK)
    ax.axvline(1, color=MUTED, lw=1, ls=(0, (3, 3)))
    ax.set_xscale("log")
    ax.set_xlim(LO, HI)
    ax.set_xticks([0.1, 0.3, 1, 3, 10, 30, 100], ["0.1", "0.3", "1", "3", "10", "30", "100"])
    title = s.split("_", 1)[-1]
    title = "vs control lineage" if title == "between" else f"{title} vs none"
    ax.set_title(f"{title}\n{rep['n_dmrs_input']:,} DMRs", fontsize=9, color=INK, loc="left")
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color("#d6d5cf")
    ax.tick_params(colors=MUTED, labelsize=8)
    ax.tick_params(axis="y", labelcolor=INK, length=0, labelsize=9)
    ax.grid(axis="x", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
axes[0].set_yticks(range(len(FEATURES)), [lab for _, lab in FEATURES])
axes[0].invert_yaxis()
fig.supxlabel("Fold enrichment vs matched background (log scale)", fontsize=9, color=MUTED, y=0.075)

expo = sets[0].split("_", 1)[0]
expo_name = {"Permethrin": "Permethrin + DEET", "Dioxin": "Dioxin"}.get(expo, expo)
fig.suptitle(f"{expo_name} sperm DMRs: repeat enrichment when the repeat must cover >= 10% vs >= 50% of the DMR",
             x=0.01, ha="left", fontsize=11, color=INK, y=0.985)
fig.legend(handles=[Line2D([], [], marker="o", ls="", color=BLUE, label="Repeat covers >= 10% of DMR bp (main run)"),
                    Line2D([], [], marker="o", ls="", color=ORANGE, label="Repeat covers >= 50% of DMR bp"),
                    Line2D([], [], marker="o", ls="", color=MUTED, mfc="#ffffff", label="hollow = p >= 0.05"),
                    Line2D([], [], color=GRAY, lw=6, alpha=0.5, label="Null 95% interval")],
           frameon=False, fontsize=8.5, loc="upper left", ncol=4, bbox_to_anchor=(0.005, 0.94))
fig.text(0.01, 0.012, "1,000 matched random sets per DMR set (same chromosome, length, CpG density); "
         "two-sided empirical p. Methylation (H1) tests do not depend on the overlap rule and are not shown.",
         fontsize=7.3, color=MUTED)
fig.tight_layout(rect=(0, 0.07, 1, 0.88))
fig.savefig(prefix + ".png", dpi=220)
print(f"wrote {prefix}.png and {prefix}.tsv")
