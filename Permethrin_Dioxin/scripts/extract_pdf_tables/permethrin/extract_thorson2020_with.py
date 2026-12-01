#!/usr/bin/env python3
"""
Extract the disease-specific sperm DMR tables (Supplemental Tables S1-S4) from
Thorson JLM, Beck D, Ben Maamar M, Nilsson EE, Skinner MK (2020) "Epigenome-wide association study for
pesticide (Permethrin and DEET) induced DNA methylation epimutation biomarkers for specific
transgenerational disease." Environ Health 19:109.
https://doi.org/10.1186/s12940-020-00666-y  (PMC7643320)

Study design ("within" comparison):
  Outbred Sprague Dawley rats. F0 gestating females were transiently exposed to a pesticide mixture,
  permethrin + the insect repellent DEET, during fetal gonadal sex determination (embryonic days 8-14).
  F3 generation (great-grand-offspring) males from the pesticide lineage were aged to 1 year.
  Sperm DNA methylation was measured by MeDIP-seq (rn6, 1 kb windows, edgeR) in an epigenome-wide
  association study. Within the F3 pesticide lineage, males WITH a given disease (or with multiple
  diseases) were compared to males WITHOUT disease. DMRs: edgeR p < 1e-04.

  file                table  disease                      output
  S1_prostate.pdf     S1     prostate disease             Thorson2020_Permethrin_F3_prostate_DMRs.tsv
  S2_kidney.pdf       S2     kidney disease               Thorson2020_Permethrin_F3_kidney_DMRs.tsv
  S3_testes.pdf       S3     testis disease               Thorson2020_Permethrin_F3_testis_DMRs.tsv
  S4_multiple.pdf     S4     multiple disease (>=2)       Thorson2020_Permethrin_F3_multiple_DMRs.tsv
  (12940_2020_666_MOESM1_ESM.zip holds the same four PDFs under their original names.)

Columns: DMR Name | Chr | Start | Stop | Length | # Sig Win | minP | maxLFC | CpG # | CpG Density |
         Gene Annotation | Gene Category
  - stop = start + length - 1 (1-based, 1 kb windows); CpG density = CpG # per 100 bp
  - maxLFC = log-fold change of methylation (disease vs non-disease); its sign gives the direction
  - Gene names are RGD symbols or Ensembl clone IDs (AABR07...). Gene/category are blank where none
    lies within 10 kb.

Parsing (word coordinates, not regexes): long gene lists wrap onto extra lines. Cells are bottom-aligned,
so a wrapped cell's extra lines sit ABOVE the row's DMR line and belong to the first DMR row at or below
them. Lines below the last row of a page carry over to the next page. Each PDF has different column
x-positions, so the Gene Annotation / Gene Category cut points are measured from each file's own rows.
Some rows print CpG density and gene with no space between them ('1.2RGD1560303'). The columns are
cut by x-position at character level, so those are split correctly. Some long gene lists are printed
over the top of the category text (S2 kidney). Gene vs category is therefore decided by content-stream
order: each cell is one run of characters, and a run starting in the category column is the category.
Wrapped gene pieces are joined with no space. Category pieces are joined with a space only when the
break fell between words.

Validation printed per table: DMR rows vs 'DMR' tokens in the text, malformed rows, unassigned lines,
name == chr:start, stop-start+1 == length, duplicates, minP < 1e-4, density == cpg_num/length*100.

Usage: python3 extract_thorson2020_with.py [input_dir] [output_dir]
       default input_dir : /home/aubnxn001/finalcoll/data/Permethrin/Within_Permethrin
       default output_dir: current directory
Requires: pdfplumber, pandas   (e.g. ~/venvs/pdfx/bin/python)
"""
import os, re, sys
import pdfplumber
import pandas as pd

IN_DIR = sys.argv[1] if len(sys.argv) > 1 else '/home/aubnxn001/finalcoll/data/Permethrin/Within_Permethrin'
OUT_DIR = sys.argv[2] if len(sys.argv) > 2 else '.'
TABLES = [('prostate', 'S1_prostate.pdf'), ('kidney', 'S2_kidney.pdf'),
          ('testis', 'S3_testes.pdf'), ('multiple', 'S4_multiple.pdf')]
P_MAX = 1e-4

NUM_COLS = ['chr', 'start', 'stop', 'length', 'n_sig_windows', 'min_p', 'max_lfc', 'cpg_num', 'cpg_density']
ROW_TOL = 3        # words within 3 pt vertically are on the same text line
ANCHOR_TOL = 3     # a line counts as 'at' a row if within 3 pt of the row's top
name_re = re.compile(r'^DMR([0-9XYMT]+):(\d+)$')
num_re = re.compile(r'^\d+(\.\d+)?$')


def lines_of(words):
    """Group words into text lines by their 'top' coordinate."""
    out = []
    for w in sorted(words, key=lambda w: (w['top'], w['x0'])):
        if out and abs(out[-1][0] - w['top']) <= ROW_TOL:
            out[-1][1].append(w)
        else:
            out.append([w['top'], [w]])
    return out


def is_anchor(ws):
    return ws[0]['x0'] < 60 and name_re.match(ws[0]['text'])


def column_cuts(pdf):
    """Measure the x cut points (density | gene | category) from this file's complete DMR rows."""
    dens_x1, gene_x0, cat_x0 = [], [], []
    for page in pdf.pages:
        # x_tolerance=1: some files leave only a ~3 pt gap between density and gene
        for _, ws in lines_of(page.extract_words(x_tolerance=1)):
            # use only clean rows: density is a separate number token (skips '1.2RGD1560303')
            if is_anchor(ws) and len(ws) >= 11 and num_re.match(ws[9]['text']):
                dens_x1.append(ws[9]['x1']); gene_x0.append(ws[10]['x0'])
                if len(ws) >= 12:
                    cat_x0.append(ws[11]['x0'])
    gene_x = (max(dens_x1) + min(gene_x0)) / 2
    if max(dens_x1) >= min(gene_x0):
        sys.exit('cannot separate CpG density from gene column')
    cat_x = min(cat_x0) - 0.5 if cat_x0 else 10 ** 6
    return gene_x, cat_x


def right_pieces(page, gene_x, cat_x):
    """Gene/category text per line, split in content-stream order.

    Some gene lists overflow and are printed ON TOP of the category text (e.g. S2 kidney:
    'AABR07004876.2' overlapping 'Development'), so cropping by x mixes the two cells.
    page.chars is in content-stream order and each cell is drawn as one run. A new run starts
    where x jumps backwards or across a wide gap. A run starting at/after cat_x is the category;
    otherwise it is the gene (and keeps any overflow)."""
    lines = []                                   # [top, [chars in stream order]]
    for c in page.chars:
        if c['x0'] < gene_x or not c['text'].strip() and c['text'] != ' ':
            continue
        for ln in lines:
            if abs(ln[0] - c['top']) <= ROW_TOL:
                ln[1].append(c); break
        else:
            lines.append([c['top'], [c]])
    out = []
    for top, cs in lines:
        runs = []
        for c in cs:
            if runs and (c['x0'] < runs[-1][-1]['x1'] - 1 or c['x0'] - runs[-1][-1]['x1'] > 6):
                runs.append([c])
            elif runs:
                runs[-1].append(c)
            else:
                runs.append([c])
        for run in runs:
            txt = ''
            for i, c in enumerate(run):
                if i and c['x0'] - run[i - 1]['x1'] > 1.5 and not txt.endswith(' '):
                    txt += ' '
                txt += c['text']
            txt = ' '.join(txt.split())
            if txt:
                out.append((top, 'cat' if run[0]['x0'] >= cat_x - 1 else 'gene', txt))
    return out


def join_cat(pieces):
    out = ''
    for t in pieces:
        if out and not out.endswith(';') and not t.startswith(';') and t[:1].isupper():
            out += ' '   # wrapped between words, e.g. 'Extracellular' / 'Matrix'
        out += t
    return out


def parse(path):
    rows, bad, unassigned, carry = [], [], [], []
    n_dmr_tokens = n_carried = 0
    with pdfplumber.open(path) as pdf:
        gene_x, cat_x = column_cuts(pdf)
        for pno, page in enumerate(pdf.pages, 1):
            H, W = page.height, page.width
            left_words = page.within_bbox((0, 0, gene_x, H)).extract_words(x_tolerance=1)
            n_dmr_tokens += sum(bool(name_re.match(w['text'])) for w in left_words)
            recs = [{'top': top, 'left': [w['text'] for w in ws], 'gene': [], 'cat': []}
                    for top, ws in lines_of(left_words) if is_anchor(ws)]
            pieces = right_pieces(page, gene_x, cat_x)
            if not recs:
                carry += [(c, t) for _, c, t in sorted(pieces)]
                continue
            for c, t in carry:                      # wrapped text from the previous page's bottom
                recs[0][c].append((-1e9 + n_carried, t)); n_carried += 1
            carry = []
            first_top = recs[0]['top']
            for top, col, text in sorted(pieces):
                if text.startswith(('Gene', 'Annotation', 'Category')) and top < first_top:
                    continue                        # column header
                r = next((r for r in recs if r['top'] >= top - ANCHOR_TOL), None)
                if r is None:
                    carry.append((col, text)); continue
                if pno == 1 and r is recs[0] and top < first_top - 60:   # page-1 title text
                    unassigned.append((pno, text)); continue
                r[col].append((top, text))
            for r in recs:
                if len(r['left']) != 10:
                    bad.append((pno, ' '.join(r['left']))); continue
                rows.append(r['left'] + [''.join(t for _, t in sorted(r['gene'])),
                                         join_cat([t for _, t in sorted(r['cat'])])])
        unassigned += [(len(pdf.pages), t) for _, t in carry]

    df = pd.DataFrame(rows, columns=['name'] + NUM_COLS + ['gene', 'gene_category'])
    for c in ['start', 'length', 'n_sig_windows', 'cpg_num']: df[c] = df[c].astype(int)
    for c in ['min_p', 'max_lfc', 'cpg_density']: df[c] = df[c].astype(float)
    # Excel may print round Stop values in scientific notation ('3.80E+07'); rebuild as start+length-1
    sci = df.stop.str.contains('E', case=False)
    df['stop'] = [int(s + l - 1) if e else int(v) for s, l, e, v in zip(df.start, df.length, sci, df.stop)]
    df['chr'] = 'chr' + df.chr.astype(str)
    return df, dict(n_dmr_tokens=n_dmr_tokens, bad=bad, unassigned=unassigned, n_carried=n_carried,
                    n_sci=int(sci.sum()), gene_x=gene_x, cat_x=cat_x)


os.makedirs(OUT_DIR, exist_ok=True)
summary = []
for disease, fname in TABLES:
    path = os.path.join(IN_DIR, fname)
    if not os.path.exists(path):
        print(f'== {disease}: {path} not found, skipped'); continue
    df, info = parse(path)
    out = os.path.join(OUT_DIR, f'Thorson2020_Permethrin_F3_{disease}_DMRs.tsv')
    df.to_csv(out, sep='\t', index=False)
    nm = df.name.str.extract(name_re)
    consistent = ('chr' + nm[0] == df.chr) & (nm[1].astype(int) == df.start)
    print(f"== {disease} ({fname}): DMR tokens in text: {info['n_dmr_tokens']}, rows written: {len(df)} -> {out}")
    print(f"   column cuts gene/category x: {info['gene_x']:.1f}/{info['cat_x']:.1f} | malformed rows: {len(info['bad'])}, "
          f"unassigned lines: {len(info['unassigned'])}, carried across pages: {info['n_carried']}")
    for b in info['bad'][:5]: print('   MALFORMED p%d: %s' % b)
    for u in info['unassigned'][:5]: print('   UNASSIGNED p%d: %s' % u)
    print(f'   name/coord mismatches: {(~consistent).sum()}, duplicates: {df.name.duplicated().sum()}, '
          f'stop-start+1 != length: {(df.stop - df.start + 1 != df.length).sum()}, '
          f"Stop rebuilt from sci notation: {info['n_sci']}")
    print(f'   max minP: {df.min_p.max():.3g} (threshold {P_MAX:g}) | hyper (LFC>0): {(df.max_lfc > 0).sum()}, '
          f'hypo (LFC<0): {(df.max_lfc < 0).sum()} | density check max abs diff: '
          f'{(df.cpg_num / df.length * 100 - df.cpg_density).abs().max():.3f}')
    print(f"   with gene: {(df.gene != '').sum()}, with category: {(df.gene_category != '').sum()} | "
          f'length median/max: {df.length.median():.0f}/{df.length.max()}')
    print('   chromosomes:', df.chr.value_counts().to_dict())
    summary.append((disease, len(df)))
print('\nDMRs per disease:', dict(summary))
