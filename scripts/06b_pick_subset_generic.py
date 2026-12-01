#!/usr/bin/env python3
"""
Step 6b (any study): pick a balanced random subset of GEO samples for realignment.

Reads the samples.txt written by 06_survey_medip.sh (one line per GSM with its characteristics) and the SRA
runinfo.csv, keeps the samples that match every --keep filter, splits them into groups by one characteristic,
and draws n samples per group with a fixed seed.

Examples
  between lineages (control vs exposed, F3 only):
    python3 06b_pick_subset_generic.py medip_X/samples.txt medip_X/runinfo.csv 5 \
        --keep "generation: F3" --group lineage > medip_X/subset.tsv
  within lineage (disease vs no disease, exposed lineage only):
    python3 06b_pick_subset_generic.py medip_X/samples.txt medip_X/runinfo.csv 5 \
        --keep "lineage: Glyphosate" --group disease --binary-disease > medip_X/subset.tsv

  --keep "field: value"   keep samples whose characteristic 'field' contains 'value' (case-insensitive);
                          repeat for several filters. Check names and values in survey.txt first.
  --group field           characteristic that defines the groups (lineage, treatment, disease, ...)
  --binary-disease        collapse the group values to 'none' ("--", "none", "no disease") vs 'disease'
  --runs-per-sample       if a GSM has several SRR runs, keep all of them (default: first run only)
  --drop "field: value"   remove samples whose characteristic equals 'value' exactly (case-insensitive),
                          e.g. --drop "disease: NA"; repeatable
  --collapse-control      group values containing 'control' (PBS control, DMSO control) become one 'control' group
  --missing-as-none       samples without the --group characteristic count as 'none' (GEO often omits
                          'disease' for males without disease); use with --binary-disease
  n = 0                   take every sample that passes the filters (no subsampling)
"""
import argparse
import re
import sys

import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("samples"); ap.add_argument("runinfo"); ap.add_argument("n", type=int)
ap.add_argument("--keep", action="append", default=[])
ap.add_argument("--group", required=True)
ap.add_argument("--binary-disease", action="store_true")
ap.add_argument("--runs-per-sample", action="store_true")
ap.add_argument("--seed", type=int, default=1)
ap.add_argument("--collapse-control", action="store_true")
ap.add_argument("--drop", action="append", default=[])
ap.add_argument("--missing-as-none", action="store_true")
a = ap.parse_args()

rows = []
for line in open(a.samples):
    gsm = re.search(r"SAMPLE = (GSM\d+)", line)
    if not gsm:
        continue
    title = re.search(r"title = ([^|]+)", line)
    ch = {k.strip().lower(): v.strip() for k, v in re.findall(r"characteristics_ch1 = ([^:|]+):([^|]*)", line)}
    rows.append({"GSM": gsm.group(1), "title": title.group(1).strip() if title else "", **ch})
s = pd.DataFrame(rows)
if s.empty:
    sys.exit("no samples parsed from " + a.samples)
sys.stderr.write(f"{len(s)} samples; characteristics: {[c for c in s.columns if c not in ('GSM', 'title')]}\n")

for f in a.keep:
    k, v = [x.strip() for x in f.split(":", 1)]
    if k.lower() not in s:
        sys.exit(f"--keep: no characteristic '{k}'")
    s = s[s[k.lower()].fillna("").str.lower().str.contains(v.lower(), regex=False)]
for f in a.drop:
    k, v = [x.strip() for x in f.split(":", 1)]
    if k.lower() in s:
        s = s[s[k.lower()].fillna("").str.strip().str.lower() != v.lower()]
g = a.group.lower()
if g not in s:
    sys.exit(f"--group: no characteristic '{a.group}'")
s["group"] = s[g].fillna("none" if a.missing_as_none else "NA")
if a.collapse_control:
    s["group"] = s["group"].where(~s["group"].str.lower().str.contains("control"), "control")
if a.binary_disease:
    s["group"] = s["group"].str.lower().isin(["--", "none", "no disease", "normal", "healthy"]).map(
        {True: "none", False: "disease"})
sys.stderr.write("after filters, samples per group: " + str(s.group.value_counts().to_dict()) + "\n")

r = pd.read_csv(a.runinfo)
r = r[r["Run"].astype(str).str.match(r"^[SED]RR")][["Run", "SampleName", "spots", "size_MB", "LibraryLayout"]]
r = r.rename(columns={"SampleName": "GSM"})
if not a.runs_per_sample:
    r = r.drop_duplicates("GSM")
s = s.merge(r, on="GSM", how="inner")
small = s.group.value_counts()
if a.n and (small < a.n).any():
    sys.exit(f"fewer than {a.n} samples with SRA runs in a group: {small.to_dict()}")
pick = s if a.n == 0 else pd.concat([x.sample(n=a.n, random_state=a.seed) for _, x in s.groupby("group")])
pick = pick.sort_values(["group", "title"])
sys.stderr.write(f"picked {a.n or 'all'} per group, {len(pick)} samples: {pick.spots.sum()/1e6:.0f} M reads, {pick.size_MB.sum()/1024:.1f} GB (SRA), "
                 f"layout {pick.LibraryLayout.value_counts().to_dict()}\n")
pick[["Run", "GSM", "title", "group", "spots", "size_MB", "LibraryLayout"]].to_csv(sys.stdout, sep="\t", index=False)
