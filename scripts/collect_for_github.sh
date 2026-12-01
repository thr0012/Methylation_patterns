#!/usr/bin/env bash
# Collect everything that belongs in the repository from the study folders on Easley into one staging
# folder with the repository layout, build the combined summary table and figure, and pack it.
# Run from the parent of the study folders:  bash collect_for_github.sh
# Then:  scp to the laptop, extract over the clone, commit, push.
set -u
B=${1:-$HOME/data_reuse_CB26}
O=$B/to_github
rm -rf "$O"
mkdir -p "$O"/{scripts/extract_pdf_tables,data/dmrs,metadata/medip_subsets,qc,results,robustness,results_medip,docs}
cd "$B" || exit 1
say() { printf '%-60s %s\n' "$1" "$2"; }
take() {  # take <source> <destination>, reporting what is missing instead of failing
  if [ -e "$1" ]; then cp -r "$1" "$2" && say "$1" "ok"; else say "$1" "MISSING"; fi
}

echo "== scripts"
for f in 0*.sh 0*.py 1*.sh 1*.py dmr_escape.py; do [ -e "$f" ] && take "$f" "$O/scripts/"; done
for d in thorson_study methoxychlor glyphosate; do
  for f in "$d"/1*_run_testable*.sh "$d"/06b_pick_subset_generic.py "$d"/12_check_untestable_dmrs.py; do
    [ -e "$f" ] && cp -n "$f" "$O/scripts/" 2>/dev/null
  done
done
for f in scripts/*.py scripts/*.sh; do [ -e "$f" ] && cp -n "$f" "$O/scripts/" 2>/dev/null; done
for f in extract_*.py */extract_*.py scripts/extract_pdf_tables/*.py; do
  [ -e "$f" ] && cp -n "$f" "$O/scripts/extract_pdf_tables/" 2>/dev/null
done
ls "$O/scripts" | tr '\n' ' '; echo
for need in 13a_union_summary.py 13_fold_by_background_figure.py; do
  [ -e "$O/scripts/$need" ] || say "scripts/$need" "MISSING (copy it in before running this script)"
done

echo; echo "== DMR tables and metadata"
take data/dmrs/. "$O/data/dmrs/"
take metadata/studies.tsv "$O/metadata/"
take qc/qc_log.tsv "$O/qc/"
for s in medip:McBirney2017 medip_thorson:Thorson2020 medip_mxc:Nilsson2020 \
         medip_kubsad:Kubsad2019 medip_benmaamar:BenMaamar2021; do
  d=${s%%:*}; n=${s##*:}
  for p in "$d/subset.tsv" "thorson_study/$d/subset.tsv" "methoxychlor/$d/subset.tsv" "glyphosate/$d/subset.tsv"; do
    [ -e "$p" ] && { cp "$p" "$O/metadata/medip_subsets/${n}_subset.tsv"; say "$p" "ok"; break; }
  done
done

echo; echo "== enrichment results (genome-wide and restricted backgrounds)"
for p in results/* methoxychlor/results/*; do [ -d "$p" ] && take "$p" "$O/results/"; done
for p in robustness/*_testfrac* thorson_study/robustness/*_testfrac* methoxychlor/robustness/*_testfrac*; do
  [ -d "$p" ] && take "$p" "$O/robustness/"
done

echo; echo "== testable-window summaries"
for s in results_medip:McBirney2017_100bp results_medip_1000:McBirney2017_1000bp \
         thorson_study/results_medip_thorson:Thorson2020_1000bp \
         methoxychlor/results_medip_mxc:Nilsson2020_1000bp \
         glyphosate/results_medip_kubsad:Kubsad2019_1000bp \
         glyphosate/results_medip_benmaamar:BenMaamar2021_1000bp; do
  d=${s%%:*}; n=${s##*:}
  mkdir -p "$O/results_medip/$n"
  take "$d/summary.tsv" "$O/results_medip/$n/"
  [ -d "$d/untestable_check" ] && take "$d/untestable_check" "$O/results_medip/$n/"
done

echo; echo "== docs"
for f in docs/*.md */docs/*.md README.md CLAUDE.md CLAUDE.local.md.example environment.yml; do
  [ -e "$f" ] && { case "$f" in *docs/*) cp "$f" "$O/docs/";; *) cp "$f" "$O/";; esac; say "$f" "ok"; }
done

echo; echo "== combined summary table and figure"
cd "$O" || exit 1
if [ -f scripts/13a_union_summary.py ]; then
  python3 scripts/13a_union_summary.py > robustness/union_summary.tsv && say "robustness/union_summary.tsv" "ok"
  python3 scripts/13_fold_by_background_figure.py robustness/union_summary.tsv robustness/fold_by_background.png \
    && say "robustness/fold_by_background.png" "ok"
  (column -t -s$'\t' robustness/union_summary.tsv 2>/dev/null || cat robustness/union_summary.tsv)
fi

echo; echo "== nothing large should appear here"
find "$O" -size +5M -printf '%s\t%p\n' | sort -rn | head
du -sh "$O"
cd "$B" && tar czf to_github.tar.gz to_github && du -sh to_github.tar.gz
echo "done: $B/to_github.tar.gz"
