#!/usr/bin/env python3
"""
Extract the dioxin DMR table (Supplemental Table S12) from
Beck D, Nilsson EE, Ben Maamar M, Skinner MK (2022) "Environmental induced transgenerational
inheritance impacts systems epigenetics in disease etiology." Sci Rep 12:5452.
https://doi.org/10.1038/s41598-022-09336-0  (PMC9018793)

Study design (from the paper):
  Outbred Hsd:Sprague Dawley rats. F0 gestating females were given dioxin (TCDD, 100 ng/kg BW/day,
  daily i.p. injection) on embryonic days 8-14 (fetal gonadal sex determination). The F3 generation
  (great-grand-offspring) males were aged to 1 year and their sperm was collected.
  Methylation was measured by MeDIP-seq, mapped to Rnor 6.0 (rn6) with Bowtie2, and
  analysed with MEDIPS + edgeR in 1 kb windows. Windows with edgeR p < 1e-06 are DMRs, and DMR edges
  are extended while neighbouring windows (within 1000 bp) have p < 0.1. S12 lists the exposure-specific
  sperm DMRs for the F3 dioxin lineage vs the control lineage ("between" comparison).
  Genes are annotated within 10 kb of the DMR; gene categories come from Panther protein classes.

S12 columns (one row per DMR, 304 pages):
  DMR Name | Chr | Start | Stop | Length | # Sig Win | minP | maxLFC | CpG # | CpG Density |
  Gene Annotation | Gene Category
  - stop = start + length - 1 (1-based, 1 kb windows)
  - minP     = smallest edgeR p-value of the windows in the DMR
  - maxLFC   = largest log-fold change of methylation (dioxin vs control); its sign gives the direction
  - CpG density = CpG # per 100 bp (cpg_num / length * 100)

Parsing: long gene lists / categories wrap onto extra lines in the PDF. Cells are bottom-aligned:
a wrapped cell's extra lines sit ABOVE the row's DMR line, never below it. Each extra line therefore
belongs to the first DMR row at or below it. Lines below the last row of a page carry over to the first
row of the next page. Gene Annotation (x 394-501) and Gene Category (x >= 501) are cropped separately,
because long gene text can run into the category column without a space.
Wrapped gene pieces are joined with no space (breaks fall inside a token or after ';').
Category pieces are joined with no space unless the break was between words
('Extracellular' + 'Matrix').

Validation printed: DMR rows vs 'DMR' tokens in the text, name == chr:start, stop-start+1 == length,
duplicates, start mod 1000 == 1, density == cpg_num/length*100, minP < 1e-6, unassigned lines.

Usage: python3 extract_beck2021_dioxin_bet.py [S12.pdf] [out.tsv]
       default in : /home/aubnxn001/finalcoll/data/Dioxin/Betn_Dioxin/S12.pdf
       default out: Beck2022_Dioxin_F3_DMRs.tsv (current directory)
Requires: pdfplumber, pandas
"""
import re, sys
import pdfplumber
import pandas as pd

PDF = sys.argv[1] if len(sys.argv) > 1 else '/home/aubnxn001/finalcoll/data/Dioxin/Betn_Dioxin/S12.pdf'
OUT = sys.argv[2] if len(sys.argv) > 2 else 'Beck2022_Dioxin_F3_DMRs.tsv'

NUM_COLS = ['chr', 'start', 'stop', 'length', 'n_sig_windows', 'min_p', 'max_lfc', 'cpg_num', 'cpg_density']
GENE_X, CAT_X = 394, 501       # column cut points (612-pt page): density ends ~392, gene starts 395.1, category 501.8
ROW_TOL = 3                    # words within 3 pt vertically are on the same text line
ANCHOR_TOL = 3                 # a line counts as 'at' a row if within 3 pt of the row's top
name_re = re.compile(r'^DMR([0-9XYMT]+):(\d+)$')


def lines_of(words):
    """Group words into text lines by their 'top' coordinate."""
    out = []
    for w in sorted(words, key=lambda w: (w['top'], w['x0'])):
        if out and abs(out[-1][0] - w['top']) <= ROW_TOL:
            out[-1][1].append(w)
        else:
            out.append([w['top'], [w]])
    return out


def join_cat(pieces):
    out = ''
    for t in pieces:
        if out and not out.endswith(';') and not t.startswith(';') and t[:1].isupper():
            out += ' '   # wrapped between words, e.g. 'Extracellular' / 'Matrix'
        out += t
    return out


rows, n_dmr_tokens, bad = [], 0, []
carry = []                      # (column, text) lines after the last row of the previous page
n_carried, orphans = 0, []
with pdfplumber.open(PDF) as pdf:
    for pno, page in enumerate(pdf.pages, 1):
        H, W = page.height, page.width
        left_words = page.within_bbox((0, 0, GENE_X, H)).extract_words()
        n_dmr_tokens += sum(bool(name_re.match(w['text'])) for w in left_words)
        anchors = [(top, [w['text'] for w in ws]) for top, ws in lines_of(left_words)
                   if ws[0]['x0'] < 60 and name_re.match(ws[0]['text'])]
        recs = [{'top': top, 'left': left, 'gene': [], 'cat': []} for top, left in anchors]
        pieces = []
        for col, x0, x1 in (('gene', GENE_X, CAT_X), ('cat', CAT_X, W)):
            for top, ws in lines_of(page.within_bbox((x0, 0, x1, H)).extract_words()):
                pieces.append((top, col, ' '.join(w['text'] for w in ws)))
        if not recs:
            carry += [(c, t) for _, c, t in sorted(pieces)]
            continue
        first_top = recs[0]['top']
        # carried lines from the previous page go to the first row on this page
        for c, t in carry:
            recs[0][c].append((-1e9 + n_carried, t)); n_carried += 1
        carry = []
        for top, col, text in sorted(pieces):
            if col == 'gene' and text.startswith('Gene'):        # column header ("Gene Annotation")
                continue
            if col == 'cat' and text.startswith('Gene Category'):
                continue
            r = next((r for r in recs if r['top'] >= top - ANCHOR_TOL), None)
            if r is None:
                carry.append((col, text))
                continue
            if r is recs[0] and top < first_top - 60:                # far above first row: title/header text
                orphans.append((pno, text))
                continue
            r[col].append((top, text))
        for r in recs:
            if len(r['left']) != 10:
                bad.append((pno, ' '.join(r['left'])))
                continue
            rows.append(r['left'] + [''.join(t for _, t in sorted(r['gene'])),
                                     join_cat([t for _, t in sorted(r['cat'])])])
if carry:
    orphans += [(len(pdf.pages), t) for _, t in carry]

df = pd.DataFrame(rows, columns=['name'] + NUM_COLS + ['gene', 'gene_category'])
for c in ['start', 'length', 'n_sig_windows', 'cpg_num']: df[c] = df[c].astype(int)
# Excel printed some round Stop values in scientific notation (e.g. 37999001-38000000 -> '3.80E+07'),
# which loses precision. Rebuild those as start+length-1 and check that it rounds to the printed value.
sci = df.stop.str.contains('E', case=False)
rebuilt = df.start + df.length - 1
approx = df.stop.astype(float)
sig = df.stop.str.extract(r'^\s*[-+]?(\d+(?:\.(\d*))?)E', flags=re.I)[1].str.len().fillna(0).astype(int) + 1
tol = 10.0 ** (pd.Series(approx).abs().apply(lambda v: int(f'{v:e}'.split('e')[1])) - sig + 1) / 2
sci_bad = sci & ((rebuilt - approx).abs() > tol)
df['stop'] = [int(r) if s_ else int(v) for r, s_, v in zip(rebuilt, sci, df.stop)]
for c in ['min_p', 'max_lfc', 'cpg_density']: df[c] = df[c].astype(float)
df['chr'] = 'chr' + df.chr.astype(str)
df.to_csv(OUT, sep='\t', index=False)

nm = df.name.str.extract(name_re)
consistent = ('chr' + nm[0] == df.chr) & (nm[1].astype(int) == df.start)
print(f'== {PDF}\n   DMR tokens in text: {n_dmr_tokens}, rows written: {len(df)} -> {OUT}')
print(f'   malformed rows: {len(bad)}, lines carried across page breaks: {n_carried}, unassigned lines: {len(orphans)}, '
      f'name/coord mismatches: {(~consistent).sum()}, duplicates: {df.name.duplicated().sum()}')
for b in bad[:5]: print('   MALFORMED p%d: %s' % b)
for o in orphans[:5]: print('   UNASSIGNED p%d: %s' % o)
print(f'   Stop in sci notation (rebuilt from start+length-1): {sci.sum()}, '
      f'rebuilt value disagrees with printed rounding: {sci_bad.sum()}')
print('   stop-start+1 != length:', (df.stop - df.start + 1 != df.length).sum(),
      '| start mod 1000:', df.start.mod(1000).value_counts().head(3).to_dict(),
      '| length mod 1000:', df.length.mod(1000).value_counts().head(2).to_dict())
print('   max minP:', df.min_p.max(), '| hyper (LFC>0):', (df.max_lfc > 0).sum(), 'hypo (LFC<0):', (df.max_lfc < 0).sum())
print('   density check (cpg_num/length*100 vs column) max abs diff:',
      round((df.cpg_num / df.length * 100 - df.cpg_density).abs().max(), 3))
print('   with gene:', (df.gene != '').sum(), '| with category:', (df.gene_category != '').sum())
print('   chromosomes:', df.chr.value_counts().to_dict())
print('   length median/max:', df.length.median(), df.length.max())
