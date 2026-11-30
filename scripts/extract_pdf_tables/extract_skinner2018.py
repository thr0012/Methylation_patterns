#!/usr/bin/env python3
"""
Extract DMR tables from the Skinner et al. 2018 (Epigenetics & Chromatin 11:8,
doi:10.1186/s13072-018-0178-0; DDT transgenerational, control vs DDT lineage sperm)
supplementary PDFs into TSV:
  Additional file 3 = Table S1 F1 DMR p<1e-6
  Additional file 4 = Table S2 F2 DMR p<1e-6
  Additional file 5 = Table S3 F3 DMR p<1e-6
MeDIP-seq, MEDIPS 100 bp windows, mapped to Rnor 6.0 (rn6).

Source: Europe PMC (PMC5827984) supplementary files, MOESM3/4/5_ESM.pdf.

Same Skinner-lab layout as McBirney 2017: no stop column, so stop = start + length - 1
(1-based). In Table S2 (F2) rows with start >= 1e8 have Start printed in Excel scientific
notation (1.01E+08); the exact start is taken from the DMR name (DMRchr:start) after checking
that it rounds to the printed value and the chromosome matches. The gene association / category cells are clipped and wrapped in the PDF, so they
cannot be recovered exactly: whatever text survives (on the DMR line plus any wrapped
continuation lines) is kept verbatim in one column, gene_annotation_and_category, which
the analysis does not use. Trailing purely numeric tokens (PDF artifacts such as a repeated
density value) are dropped.

Validation printed per table: rows parsed vs DMR lines, name == chr:start, duplicates,
start mod 100 == 1, CpG density == cpg_num / length * 100.

Usage: python3 extract_skinner2018.py F1.pdf F2.pdf F3.pdf   (writes Skinner2018_F*_DMRs.tsv)
Requires: pdfplumber, pandas
"""
import re
import sys

import pandas as pd
import pdfplumber

ROW = re.compile(r'^DMR(\S+?):(\d+)\s+(\S+)\s+(\d+)\s+(\d+)\s+(\d+)\s+([0-9.]+E[-+]?\d+)\s+(\d+)\s+([0-9.]+)(?:\s+(.*))?$')
NUM = re.compile(r'^[0-9.]+$')
HEADER_PREFIXES = ('Supplemental Table', 'DMR Name', '(bp)')

for path, gen in zip(sys.argv[1:4], ('F1', 'F2', 'F3')):
    rows, bad, n_dmr_like, n_cont, n_numeric_tail, n_sci_start = [], [], 0, 0, 0, 0
    with pdfplumber.open(path) as pdf:
        for pg in pdf.pages:
            for line in (pg.extract_text() or '').splitlines():
                line = line.strip()
                if not line:
                    continue
                if line.startswith('DMR') and ':' in line.split()[0] and not line.startswith('DMR Name'):
                    n_dmr_like += 1
                    m = ROW.match(line)
                    if not m:  # PDF glued the name to the chr column: DMR10:101600401 + 10 -> DMR10:10160040110
                        tok = line.split()
                        c = tok[0][3:].split(':')[0]
                        if len(tok) > 1 and tok[0] == f"DMR{c}:{tok[1]}{c}":
                            m = ROW.match(f"DMR{c}:{tok[1]} {c} " + " ".join(tok[1:]))
                    if not m:  # Start printed in Excel scientific notation (1.01E+08): take it from the name
                        tok = line.split()
                        nc, npos = tok[0][3:].split(':', 1)
                        if len(tok) > 2 and re.match(r'^[0-9.]+E\+\d+$', tok[2]) and tok[1] == nc \
                                and npos.isdigit() and abs(float(tok[2]) - int(npos)) <= 0.5 * 10 ** (len(npos) - 3):
                            m = ROW.match(' '.join([tok[0], tok[1], npos] + tok[3:]))
                            if m:
                                n_sci_start += 1
                    if not m:
                        bad.append(line)
                        continue
                    g = list(m.groups())
                    tail = (g[9] or '').split()
                    while tail and NUM.match(tail[-1]):
                        tail.pop()
                        n_numeric_tail += 1
                    g[9] = ' '.join(tail)
                    rows.append(g)
                elif line.startswith(HEADER_PREFIXES) or re.match(r'^F\d DMR p<', line):
                    continue
                elif rows:  # wrapped gene/category text belongs to the previous DMR
                    rows[-1][9] = (rows[-1][9] + ' ' + line).strip()
                    n_cont += 1

    df = pd.DataFrame(rows, columns=['name_chr', 'name_pos', 'chr', 'start', 'length', 'n_sig_windows',
                                     'min_p', 'cpg_num', 'cpg_density_pct', 'gene_annotation_and_category'])
    df['name'] = 'DMR' + df.name_chr + ':' + df.name_pos
    for c in ['start', 'length', 'n_sig_windows', 'cpg_num']:
        df[c] = df[c].astype(int)
    df['min_p'] = df.min_p.astype(float)
    df['cpg_density_pct'] = df.cpg_density_pct.astype(float)
    df['chr'] = 'chr' + df.chr.astype(str)
    df['stop'] = df.start + df.length - 1
    consistent = (df.name_chr.radd('chr') == df.chr) & (df.name_pos.astype(int) == df.start)
    df = df[['name', 'chr', 'start', 'stop', 'length', 'n_sig_windows', 'min_p', 'cpg_num',
             'cpg_density_pct', 'gene_annotation_and_category']]
    out = f'Skinner2018_{gen}_DMRs.tsv'
    df.to_csv(out, sep='\t', index=False)

    print(f'== {gen}: lines starting with DMR: {n_dmr_like}, parsed: {len(df)}, unparsed: {len(bad)}, '
          f'name/coord mismatches: {(~consistent).sum()}, duplicates: {df.name.duplicated().sum()}')
    print(f'   wrapped annotation lines merged: {n_cont}, numeric tail tokens dropped: {n_numeric_tail}, '
          f'sci-notation starts recovered from name: {n_sci_start}')
    for b in bad[:5]:
        print('   UNPARSED:', b)
    print('   max min_p:', df.min_p.max(), '| start mod 100:', df.start.mod(100).value_counts().head(3).to_dict(),
          '| length mod 100:', df.length.mod(100).value_counts().head(2).to_dict())
    print('   chromosomes:', df.chr.value_counts().to_dict())
    print('   length median/max:', df.length.median(), df.length.max(),
          '| density check (cpg_num/length*100 vs column) max abs diff:',
          round((df.cpg_num / df.length * 100 - df.cpg_density_pct).abs().max(), 2))
