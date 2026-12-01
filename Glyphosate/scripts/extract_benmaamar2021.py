#!/usr/bin/env python3
"""
Extract DMR tables from Ben Maamar et al. 2021 (Epigenetics 16:1150-1167, glyphosate EWAS,
GSE118557 + GSE152678) supplementary PDFs into TSV. Same Skinner lab layout as Nilsson et al.
2020 and Thorson et al. 2020 (1000 bp windows):
  S2 glyphosate vs control lineage (BETWEEN lineages, p<1e-5)   <- the set that separates design from window size
  S3 prostate, S4 kidney, S5 obesity, S6 multiple disease vs no disease (WITHIN the glyphosate lineage, p<1e-4)

Both comparisons come from the same study, the same males and the same 1000 bp windows, so this is
the one data set in the project where comparison design varies with window size held constant.

Repairs (same two defects as Nilsson 2020): stop printed in scientific notation (3.00E+07,
recomputed as start + length - 1); CpG density glued to a gene name beginning with a digit
(0.657SK = 0.65 + 7SK), checked against cpg_num / length.

Usage, from the repo root:
  python3 scripts/extract_pdf_tables/extract_benmaamar2021.py <suppl_dir>
where <suppl_dir> holds the unzipped supplement (KEPI_A_1853319_SM7144.zip from
https://pmc.ncbi.nlm.nih.gov/articles/PMC8510602/). Writes data/dmrs/<set_id>_DMRs.tsv.
Requires: pdfplumber, pandas
"""
import pdfplumber, re, sys, os, glob, pandas as pd

pat = re.compile(r'^DMR(\S+?):(\d+)\s+(\S+)\s+(\d+)\s+([0-9.]+(?:E\+\d+)?)\s+(\d+)\s+(\d+)\s+([0-9.]+E[-+]?\d+)\s+(-?[0-9.]+(?:E[-+]?\d+)?)\s+(\d+)\s+(\d+(?:\.\d+)?)\s*(.*)$')

# table glob -> (set_id, DMR count reported in the paper)
SETS = [
    ("SuppTable-S2_siteTable.glyphosate*.pdf",  "BenMaamar2021_S2_lineage",  340),
    ("SuppTable-S3_siteTable.prostate*.pdf",    "BenMaamar2021_S3_prostate", 242),
    ("SuppTable-S4_siteTable.kidney*.pdf",      "BenMaamar2021_S4_kidney",   180),
    ("SuppTable-S5_siteTable.obese*.pdf",       "BenMaamar2021_S5_obesity",  250),
    ("SuppTable-S6_siteTable.multiple2p*.pdf",  "BenMaamar2021_S6_multiple", 345),
]
suppl = sys.argv[1]
outdir = os.path.join("data", "dmrs"); os.makedirs(outdir, exist_ok=True)
fails = 0

for pattern, set_id, n_expected in SETS:
    hits = glob.glob(os.path.join(suppl, pattern))
    if not hits:
        print(f"== {set_id}: NO FILE matching {pattern}"); fails += 1; continue
    path = hits[0]
    rows, bad, n = [], [], 0
    with pdfplumber.open(path) as pdf:
        for pg in pdf.pages:
            for line in (pg.extract_text() or '').splitlines():
                line = line.strip()
                if not (line.startswith('DMR') and ':' in line.split()[0]): continue
                n += 1
                m = pat.match(line)
                (rows.append(m.groups()) if m else bad.append(line))
    df = pd.DataFrame(rows, columns=['name_chr','name_pos','chr','start','stop','length',
                                     'n_sig_windows','min_p','max_log2fc','cpg_num',
                                     'cpg_density_pct','gene_annotation_and_category'])
    name_ok = (df.name_chr == df.chr) & (df.name_pos == df.start)
    df['name'] = 'DMR' + df.name_chr + ':' + df.name_pos
    df['stop_in_pdf'] = df['stop']
    for c in ['start','length','n_sig_windows','cpg_num']: df[c] = df[c].astype(int)
    df['stop'] = df['start'] + df['length'] - 1          # PDF sometimes prints stop as 3.00E+07
    sci = df['stop_in_pdf'].str.contains('E')
    assert (df.loc[~sci,'stop_in_pdf'].astype(int) == df.loc[~sci,'stop']).all(), "stop mismatch"
    df['gene_annotation_and_category'] = (df['gene_annotation_and_category']
                                          .str.replace(r'\s+', ' ', regex=True).str.strip()
                                          .replace('', pd.NA))
    # density glued to a gene name starting with a digit: move the digits back to the gene
    glued = 0
    for i in df.index:
        dstr = df.at[i, 'cpg_density_pct']
        calc = df.at[i, 'cpg_num'] / df.at[i, 'length'] * 100
        k = 0
        while abs(float(dstr[:len(dstr) - k]) - calc) > 0.006 and k < len(dstr.split('.')[-1]) - 1:
            k += 1
        if k and abs(float(dstr[:len(dstr) - k]) - calc) <= 0.006:
            tail = df.at[i, 'gene_annotation_and_category']
            df.at[i, 'gene_annotation_and_category'] = dstr[len(dstr) - k:] + ('' if pd.isna(tail) else tail)
            df.at[i, 'cpg_density_pct'] = dstr[:len(dstr) - k]
            glued += 1
    for c in ['min_p','max_log2fc','cpg_density_pct']: df[c] = df[c].astype(float)
    df['chr'] = 'chr' + df.chr
    out = df[['name','chr','start','stop','length','n_sig_windows','min_p','max_log2fc',
              'cpg_num','cpg_density_pct','gene_annotation_and_category']]
    p = os.path.join(outdir, f"{set_id}_DMRs.tsv")
    out.to_csv(p, sep='\t', index=False)

    ok = len(out) == n_expected and len(bad) == 0 and (~name_ok).sum() == 0 and out.name.duplicated().sum() == 0
    fails += 0 if ok else 1
    print(f"== {set_id}: DMR lines {n}, parsed {len(out)}, expected {n_expected}, "
          f"unparsed {len(bad)}, name mismatch {(~name_ok).sum()}, dup {out.name.duplicated().sum()}  "
          f"[{'PASS' if ok else 'CHECK'}] -> {p}")
    for b in bad[:4]: print('   UNPARSED:', b)
    print(f"   stops recomputed from scientific notation: {sci.sum()} | density/gene split repaired: {glued}")
    print(f"   stop-start+1==length: {(out.stop-out.start+1==out.length).mean():.3f} | "
          f"start mod 1000: {out.start.mod(1000).value_counts().head(2).to_dict()} | max p {out.min_p.max():.2e}")
    print(f"   density check max diff {(out.cpg_num/out.length*100-out.cpg_density_pct).abs().max():.3f} | "
          f"hyper (LFC>0) {(out.max_log2fc>0).sum()} / hypo {(out.max_log2fc<0).sum()} | "
          f"chrs {out.chr.nunique()} incl. {sorted(set(out.chr)-{f'chr{i}' for i in range(1,21)})}")
sys.exit(1 if fails else 0)
