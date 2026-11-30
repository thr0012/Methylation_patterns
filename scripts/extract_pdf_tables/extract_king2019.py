#!/usr/bin/env python3
"""
Extract disease-specific DMR tables from King et al. 2019 (Environmental Epigenetics 5:dvz008,
doi:10.1093/eep/dvz008; F3 DDT lineage sperm, disease vs no-disease males) into TSV:
  Supp Table S4 late puberty p<1e-8     Supp Table S7 testis disease p<1e-5
  Supp Table S5 prostate disease p<1e-5 Supp Table S8 obesity p<1e-5
  Supp Table S6 kidney disease p<1e-7   Supp Table S9 multiple disease p<1e-5
MeDIP-seq, MEDIPS 100 bp windows, mapped to Rnor 6.0 (rn6).

Source: Europe PMC (PMC6536675) supplementary file dvz008_supplementary_data.zip,
Supp_Table_S4..S9_DDT-1yr.pdf.

Columns: DMR Name, Chr, Start, Length, SigWin, minP, Ratio Dis/Non, CpG #, CpG Density,
gene annotation, gene category. No stop column: stop = start + length - 1 (1-based).
Repairs:
  - CpG density glued to the gene name (1.5Pex3): when the gene starts with a digit the split
    is chosen so the density best matches cpg_num / length * 100.
  - Start in Excel scientific notation (1.01E+08): exact start taken from the DMR name, after
    checking it rounds to the printed value and the chromosome matches.
  - DMR name glued to the chr column (as in the McBirney tables).
  - Wrapped gene/category text (lines not starting with DMR) is appended to the previous row;
    the annotation is clipped in the PDF and kept verbatim in gene_annotation_and_category.
Validation printed per table: rows parsed vs DMR lines, name == chr:start, duplicates,
start mod 100 == 1, max min_p vs table threshold, density check.

Usage: python3 extract_king2019.py S4.pdf S5.pdf S6.pdf S7.pdf S8.pdf S9.pdf
       (writes King2019_S4_puberty_DMRs.tsv ... King2019_S9_multiple_DMRs.tsv)
Requires: pdfplumber, pandas
"""
import re
import sys

import pandas as pd
import pdfplumber

SETS = [('S4_puberty', 1e-8), ('S5_prostate', 1e-5), ('S6_kidney', 1e-7),
        ('S7_testis', 1e-5), ('S8_obesity', 1e-5), ('S9_multiple', 1e-5)]
ROW = re.compile(r'^DMR(\S+?):(\d+)\s+(\S+)\s+(\d+)\s+(\d+)\s+(\d+)\s+([0-9.]+E[-+]?\d+)\s+([0-9.]+)\s+(\d+)\s+(\S+)(?:\s+(.*))?$')
SKIP = re.compile(r'^(Supplemental Table|DMR Name|# Ratio|.* DMRs p<)')


def split_density(tok, cpg_num, length):
    """'1.5Pex3' -> (1.5, 'Pex3'); '0.657SK' -> (0.65, '7SK') using cpg_num/length."""
    m = re.match(r'^(\d+(?:\.\d*)?)(.*)$', tok)
    if not m:
        return None
    num, rest = m.groups()
    if not rest or not rest[0].isdigit() and rest[0] != '.':
        if num.endswith('.'):
            return None
        return float(num), rest
    target = cpg_num / length * 100
    best = None
    for k in range(1, len(num) + 1):
        head, tail = num[:k], num[k:] + rest
        if head.endswith('.'):
            continue
        d = abs(float(head) - target)
        if best is None or d < best[0]:
            best = (d, float(head), tail)
    return best[1], best[2]


for path, (lab, thr) in zip(sys.argv[1:], SETS):
    rows, bad, n_dmr_like, n_cont, n_sci, n_glued = [], [], 0, 0, 0, 0
    with pdfplumber.open(path) as pdf:
        for pg in pdf.pages:
            for line in (pg.extract_text() or '').splitlines():
                line = line.strip()
                if not line or SKIP.match(line):
                    continue
                if line.startswith('DMR') and ':' in line.split()[0]:
                    n_dmr_like += 1
                    tok = line.split()
                    nc, npos = tok[0][3:].split(':', 1)
                    if len(tok) > 1 and tok[0] == f"DMR{nc}:{tok[1]}{nc}":  # name glued to chr
                        npos = tok[1]
                        tok = [f"DMR{nc}:{npos}", nc] + tok[1:]
                    if len(tok) > 2 and re.match(r'^[0-9.]+E\+\d+$', tok[2]) and tok[1] == nc and npos.isdigit() \
                            and abs(float(tok[2]) - int(npos)) <= 0.5 * 10 ** (len(npos) - 3):
                        tok[2] = npos
                        n_sci += 1
                    m = ROW.match(' '.join(tok))
                    if not m:
                        bad.append(line)
                        continue
                    g = list(m.groups())
                    length, cpg_num = int(g[4]), int(g[8])
                    sd = split_density(g[9], cpg_num, length)
                    if sd is None:
                        bad.append(line)
                        continue
                    dens, glued = sd
                    if glued:
                        n_glued += 1
                    ann = ' '.join(x for x in (glued, g[10] or '') if x)
                    rows.append(g[:9] + [dens, ann])
                elif rows:
                    rows[-1][10] = (rows[-1][10] + ' ' + line).strip()
                    n_cont += 1

    df = pd.DataFrame(rows, columns=['name_chr', 'name_pos', 'chr', 'start', 'length', 'n_sig_windows', 'min_p',
                                     'ratio_dis_non', 'cpg_num', 'cpg_density_pct', 'gene_annotation_and_category'])
    df['name'] = 'DMR' + df.name_chr + ':' + df.name_pos
    for c in ['start', 'length', 'n_sig_windows', 'cpg_num']:
        df[c] = df[c].astype(int)
    for c in ['min_p', 'ratio_dis_non', 'cpg_density_pct']:
        df[c] = df[c].astype(float)
    df['chr'] = 'chr' + df.chr.astype(str)
    df['stop'] = df.start + df.length - 1
    consistent = (df.name_chr.radd('chr') == df.chr) & (df.name_pos.astype(int) == df.start)
    df = df[['name', 'chr', 'start', 'stop', 'length', 'n_sig_windows', 'min_p', 'ratio_dis_non', 'cpg_num',
             'cpg_density_pct', 'gene_annotation_and_category']]
    out = f'King2019_{lab}_DMRs.tsv'
    df.to_csv(out, sep='\t', index=False)

    print(f'== {lab}: lines starting with DMR: {n_dmr_like}, parsed: {len(df)}, unparsed: {len(bad)}, '
          f'name/coord mismatches: {(~consistent).sum()}, duplicates: {df.name.duplicated().sum()}')
    print(f'   wrapped lines merged: {n_cont}, sci-notation starts recovered: {n_sci}, density glued to gene: {n_glued}')
    for b in bad[:5]:
        print('   UNPARSED:', b)
    print(f'   max min_p: {df.min_p.max():.3g} (threshold {thr:g}) | start mod 100:',
          df.start.mod(100).value_counts().head(3).to_dict(), '| length mod 100:',
          df.length.mod(100).value_counts().head(2).to_dict())
    print('   ratio dis/non <1 / >1:', int((df.ratio_dis_non < 1).sum()), '/', int((df.ratio_dis_non > 1).sum()),
          '| length median/max:', df.length.median(), df.length.max(),
          '| density check max abs diff:', round((df.cpg_num / df.length * 100 - df.cpg_density_pct).abs().max(), 3))
