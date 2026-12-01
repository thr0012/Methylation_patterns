#!/usr/bin/env bash
# Download public inputs for the DMR escape analysis of the dioxin and permethrin (+DEET) sperm DMR sets.
# Run on the ASAX login node (or any machine with internet): compute nodes may have no internet access.
# Usage: bash 00_download.sh [ref_dir]      (default: /home/aubnxn001/finalcoll/ref, the path run_easley.sh reads)
set -euo pipefail

REF=${1:-/home/aubnxn001/finalcoll/ref}
DMRS=${DMRS:-/home/aubnxn001/finalcoll/data}       # extracted DMR tables (not downloaded: made from the PDFs)
SCRIPTS=${SCRIPTS:-/home/aubnxn001/finalcoll/Scripts}
mkdir -p "$REF"/{genome,annot,methyl/gd18,methyl/sperm}

UCSC=https://hgdownload.soe.ucsc.edu/goldenPath/rn6

# 1) Genome: rn6 = Rnor_6.0. Beck et al. 2022 states its reads were mapped to Rnor 6.0. The other three
#    papers are from the same Skinner-lab pipeline (MeDIP-seq, 1 kb windows). 03_check_dmr_assembly.py
#    checks each table against rn6 (run_easley.sh MODE=check).
wget -nc -P "$REF/genome" "$UCSC/bigZips/rn6.fa.gz"
wget -nc -P "$REF/genome" "$UCSC/bigZips/rn6.chrom.sizes"

# 2) Annotation tracks (UCSC table dumps). Missing tracks are skipped, not fatal
#    (genomicSuperDups does not exist for rn6).
for t in rmsk gap genomicSuperDups simpleRepeat cpgIslandExt; do
  wget -nc -P "$REF/annot" "$UCSC/database/${t}.txt.gz" || echo "WARN: ${t} not available for rn6, skipping"
done

# 3) Germ cell methylomes, El Omri-Charai et al. 2023 (GSE220440), the escape reference:
#    GD18 gonocytes GSM6801700-GSM6801703 and adult spermatozoa GSM6801728-GSM6801731 (Bismark .cov).
#    List the processed files first, then download only these 8 samples.
GEO=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE220nnn/GSE220440
wget -q -O "$REF/methyl/GSE220440_suppl_listing.html" "$GEO/suppl/" || true
echo "Series-level files:"; grep -o 'href="[^"]*"' "$REF/methyl/GSE220440_suppl_listing.html" | cut -d'"' -f2 | grep -v '^\?' || true
wget -q -O "$REF/methyl/GSE220440_family.soft.gz" "$GEO/soft/GSE220440_family.soft.gz" || true
echo
echo "Sample titles (GD18 gonocytes = GSM6801700-03, adult sperm = GSM6801728-31):"
zcat "$REF/methyl/GSE220440_family.soft.gz" 2>/dev/null | grep -E '^\^SAMPLE|^!Sample_title|^!Sample_supplementary_file' | paste - - - \
  | grep -E 'GSM68017(0[0-3]|2[89]|3[01])' || true
echo
echo "Next: download the .cov.gz file of each sample above (ftp link in !Sample_supplementary_file):"
echo "  GSM6801700-GSM6801703 (GD18 gonocytes)   -> $REF/methyl/gd18/"
echo "  GSM6801728-GSM6801731 (adult sperm)      -> $REF/methyl/sperm/"
echo "  e.g.  wget -nc -P $REF/methyl/gd18 <ftp link>"
echo

# 4) DMR tables: not downloaded. They are extracted from the supplementary PDFs of four papers
#    (scripts in $SCRIPTS/extract_pdf_tables/). Status of each table:
check () { [ -s "$1" ] && echo "     [ok]      $1 ($(($(wc -l < "$1") - 1)) DMRs)" || echo "     [MISSING] $1"; }
echo "4) DMR tables (rn6, 1-based, MeDIP-seq 1 kb windows; extracted from the papers' supplementary PDFs)"
echo
echo "   DIOXIN (TCDD 100 ng/kg/day, F0 gestation E8-E14; F3 sperm)"
echo "   a) Between lineages, dioxin vs control, edgeR p<1e-6"
echo "      Beck D, Nilsson EE, Ben Maamar M, Skinner MK (2022) Sci Rep 12:5452"
echo "      https://doi.org/10.1038/s41598-022-09336-0   Supplemental Table S12"
echo "      PDF: $DMRS/Dioxin/Betn_Dioxin/S12.pdf"
echo "      extract: $SCRIPTS/extract_pdf_tables/dioxin/extract_beck2021_dioxin_bet.py"
check "$DMRS/Dioxin/Betn_Dioxin/Beck2022_Dioxin_F3_DMRs.tsv"
echo "   b) Within the F3 dioxin lineage, disease vs no disease, edgeR p<1e-4"
echo "      Ben Maamar M, Nilsson E, Thorson JLM, Beck D, Skinner MK (2021) Environ Res 192:110279"
echo "      https://doi.org/10.1016/j.envres.2020.110279   Supplemental Tables S2-S5"
echo "      PDFs: $DMRS/Dioxin/Within_Dioxin/DMR_{prostate,kidney,obesity,testis}.pdf"
echo "      extract: $SCRIPTS/extract_pdf_tables/dioxin/extract_mammar_with.py"
for d in prostate kidney obesity testis; do check "$DMRS/Dioxin/Within_Dioxin/BenMaamar2021_Dioxin_F3_${d}_DMRs.tsv"; done
echo
echo "   PERMETHRIN + DEET (permethrin 150 + DEET 40 mg/kg/day, F0 gestation E8-E14; F3 sperm)"
echo "   c) Between lineages, pesticide vs control, edgeR p<1e-6"
echo "      Beck D, Nilsson EE, Ben Maamar M, Skinner MK (2022) Sci Rep 12:5452"
echo "      https://doi.org/10.1038/s41598-022-09336-0   Supplemental Table S10 ('Pesticides')"
echo "      PDF: $DMRS/Permethrin/Betn_Permethrin/S10.pdf"
echo "      extract: $SCRIPTS/extract_pdf_tables/permethrin/extract_beck2021_permethrin_bet.py"
check "$DMRS/Permethrin/Betn_Permethrin/Beck2022_Permethrin_F3_DMRs.tsv"
echo "   d) Within the F3 pesticide lineage, disease vs no disease, edgeR p<1e-4"
echo "      Thorson JLM, Beck D, Ben Maamar M, Nilsson EE, Skinner MK (2020) Environ Health 19:109"
echo "      https://doi.org/10.1186/s12940-020-00666-y   Supplemental Tables S1-S4"
echo "      PDFs: $DMRS/Permethrin/Within_Permethrin/S{1_prostate,2_kidney,3_testes,4_multiple}.pdf"
echo "      extract: $SCRIPTS/extract_pdf_tables/permethrin/extract_thorson2020_with.py"
for d in prostate kidney testis multiple; do check "$DMRS/Permethrin/Within_Permethrin/Thorson2020_Permethrin_F3_${d}_DMRs.tsv"; done
echo
echo "   To re-create a missing table, run its extract script from the folder holding its PDF(s), e.g."
echo "     cd $DMRS/Dioxin/Within_Dioxin && ~/venvs/pdfx/bin/python $SCRIPTS/extract_pdf_tables/dioxin/extract_mammar_with.py"
echo
echo "Then:  python3 $SCRIPTS/01_check_assembly.py $REF/genome/rn6.fa.gz $REF/methyl/gd18/GSM6801701*.cov.gz"
echo "       qsub -v MODE=check $SCRIPTS/run_easley.sh   (then MODE=within, MODE=between, MODE=compare)"
