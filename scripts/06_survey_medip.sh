#!/usr/bin/env bash
# Step 6a (exploratory): survey the raw MeDIP-seq data of McBirney 2017 before downloading anything.
#   - lists every SRA run of PRJNA385883 / GSE98683 with sample title, layout, read count and size
#   - clones the Skinner lab MeDIP-seq code and greps the parameters that define testable windows
# Usage (Easley login node, needs internet): bash scripts/06_survey_medip.sh medip
set -euo pipefail
OUT=${1:-medip}
mkdir -p "$OUT"
EU=https://eutils.ncbi.nlm.nih.gov/entrez/eutils

# 1) SRA run table for the BioProject
echo "== SRA runs for PRJNA385883"
WEB=$(curl -s "$EU/esearch.fcgi?db=sra&term=PRJNA385883&usehistory=y")
WEBENV=$(echo "$WEB" | grep -o '<WebEnv>[^<]*' | cut -d'>' -f2)
KEY=$(echo "$WEB" | grep -o '<QueryKey>[^<]*' | cut -d'>' -f2)
curl -s "$EU/efetch.fcgi?db=sra&query_key=$KEY&WebEnv=$WEBENV&rettype=runinfo&retmode=text" > "$OUT/runinfo.csv"
python3 - "$OUT/runinfo.csv" <<'EOF'
import sys, pandas as pd
r = pd.read_csv(sys.argv[1])
r = r[r["Run"].astype(str).str.startswith(("SRR", "ERR", "DRR"))]
cols = [c for c in ["Run", "SampleName", "LibraryName", "LibraryLayout", "spots", "avgLength", "size_MB", "Experiment"] if c in r]
print(r[cols].to_string(index=False))
print(f"\n{len(r)} runs, {r['size_MB'].sum()/1024:.1f} GB compressed (SRA), {r['spots'].sum()/1e6:.0f} M reads")
EOF

# 2) sample titles from GEO (map GSM -> F1/F2/F3, control/atrazine)
echo; echo "== GEO sample titles (GSE98683)"
curl -s "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE98nnn/GSE98683/soft/GSE98683_family.soft.gz" -o "$OUT/GSE98683_family.soft.gz"
zcat "$OUT/GSE98683_family.soft.gz" | grep -E '^\^SAMPLE|^!Sample_title|^!Sample_relation = SRA' | paste - - - | sed 's/!Sample_//g'

# 3) Skinner lab pipeline parameters
echo; echo "== Skinner lab MeDIP-seq code: parameters"
[ -d "$OUT/MeDIP-seq" ] || git clone -q https://github.com/skinnerlab/MeDIP-seq "$OUT/MeDIP-seq"
grep -rniE "bowtie2|MAPQ|-q [0-9]|rmdup|markdup|uniq|window_size|ws *=|extend|shift|minRowSum|minRow|edgeR|p.value|pValue|maxPvalue" \
  "$OUT/MeDIP-seq" --include=*.R --include=*.r --include=*.sh --include=*.py --include=*.md --include=*.txt | head -60
