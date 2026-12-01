#!/usr/bin/env bash
#PBS -N dmr_escape
#PBS -l select=1:ncpus=1:mem=24gb
#PBS -l walltime=03:00:00
#PBS -j oe
# DMR escape analysis for the dioxin and permethrin DMR sets (10 sets, one dmr_escape.py run each).
# PBS version (ASAX). The mode is passed with -v MODE=... ; the script can also be run directly with bash.
#
# Modes:
#   check     03_check_dmr_assembly.py on every DMR table (rn6 CpG recount vs the paper's cpg_num)
#   within    the 8 within-lineage (disease vs no disease) sets   - small, default resources are enough
#   between   the 2 between-lineage (exposure vs control) sets     - large: give the job more memory/time
#   compare   04_compare.py per exposure (results/Dioxin, results/Permethrin)
#   all       within + between + compare
#   robustfig 05_robustness_figure.py per exposure: $BASE (10% overlap) vs $OUT (e.g. 50% overlap)
#
# Submit from /home/aubnxn001/finalcoll (results/ is written there):
#   qsub -q large -v MODE=check   Scripts/run_easley.sh
#   qsub -q large -v MODE=within  Scripts/run_easley.sh
#   qsub -q large -v MODE=between -l select=1:ncpus=1:mem=96gb -l walltime=24:00:00 Scripts/run_easley.sh
#   qsub -q large -v MODE=compare Scripts/run_easley.sh        # after the within and between jobs have finished
# or interactively:  bash Scripts/run_easley.sh check
#
# Robustness run (repeat must cover >= 50% of the DMR; results go to robustness/overlap50, main results untouched):
#   qsub -q large -v MODE=within,MIN_OVERLAP=0.5,OUT=robustness/overlap50 Scripts/run_easley.sh
#   qsub -q large -v MODE=between,MIN_OVERLAP=0.5,OUT=robustness/overlap50 -l select=1:ncpus=1:mem=96gb -l walltime=24:00:00 Scripts/run_easley.sh
#   then:  OUT=robustness/overlap50 bash Scripts/run_easley.sh robustfig
#
# Paths can be overridden with -v, e.g.  qsub -v MODE=within,REF=/path/to/ref Scripts/run_easley.sh
# ASAX: 24gb+ exceeds the default queues (small 4gb, medium 16gb), so submit to -q large (max 120gb).
set -euo pipefail
cd "${PBS_O_WORKDIR:-.}"

SCRIPTS=${SCRIPTS:-/home/aubnxn001/finalcoll/Scripts}    # dmr_escape.py, 03_check_dmr_assembly.py, 04_compare.py
DMRS=${DMRS:-/home/aubnxn001/finalcoll/data}             # extracted DMR tables (Dioxin/, Permethrin/)
REF=${REF:-/home/aubnxn001/finalcoll/ref}               # 00_download.sh output: genome/, annot/, methyl/
OUT=${OUT:-results}
PY=${PY:-python3}                                        # needs numpy, pandas, matplotlib
NPERM=${NPERM:-1000}
MIN_OVERLAP=${MIN_OVERLAP:-0.1}                          # fraction of DMR bp a repeat must cover (robustness: 0.5)
BASE=${BASE:-results}                                    # robustfig mode: main (10% overlap) results to compare against

COMMON="--genome $REF/genome/rn6.fa.gz --gap $REF/annot/gap.txt.gz --rmsk $REF/annot/rmsk.txt.gz \
  --simple $REF/annot/simpleRepeat.txt.gz --cpgi $REF/annot/cpgIslandExt.txt.gz \
  --gd18 $REF/methyl/gd18/*.cov.gz --sperm $REF/methyl/sperm/*.cov.gz --n-perm $NPERM --min-overlap $MIN_OVERLAP"
run () { $PY "$SCRIPTS/dmr_escape.py" $COMMON "$@"; }

# set name | DMR table | label        (result folder = $OUT/<Exposure>/<set name>)
BETWEEN=(
  "Dioxin|Dioxin_between|$DMRS/Dioxin/Betn_Dioxin/Beck2022_Dioxin_F3_DMRs.tsv|Beck 2022 dioxin F3 vs control (p<1e-6)"
  "Permethrin|Permethrin_between|$DMRS/Permethrin/Betn_Permethrin/Beck2022_Permethrin_F3_DMRs.tsv|Beck 2022 permethrin+DEET F3 vs control (p<1e-6)"
)
WITHIN=()
for d in prostate kidney obesity testis; do
  WITHIN+=("Dioxin|Dioxin_${d}|$DMRS/Dioxin/Within_Dioxin/BenMaamar2021_Dioxin_F3_${d}_DMRs.tsv|Ben Maamar 2021 dioxin F3 ${d} vs none (p<1e-4)")
done
for d in prostate kidney testis multiple; do
  WITHIN+=("Permethrin|Permethrin_${d}|$DMRS/Permethrin/Within_Permethrin/Thorson2020_Permethrin_F3_${d}_DMRs.tsv|Thorson 2020 permethrin+DEET F3 ${d} vs none (p<1e-4)")
done

run_sets () {
  for s in "$@"; do
    IFS='|' read -r expo name tsv label <<< "$s"
    [ -f "$tsv" ] || { echo "MISSING: $tsv"; exit 1; }
    echo "=== $name  ($tsv)"
    run --dmrs "$tsv" --label "$label" --out "$OUT/$expo/$name"
  done
}

MODE=${1:-${MODE:-within}}
case "$MODE" in
  check)
    for s in "${BETWEEN[@]}" "${WITHIN[@]}"; do
      IFS='|' read -r expo name tsv label <<< "$s"
      echo "=== $name"; $PY "$SCRIPTS/03_check_dmr_assembly.py" "$tsv" "$REF/genome/rn6.fa.gz"
    done ;;
  within)  run_sets "${WITHIN[@]}" ;;
  between) run_sets "${BETWEEN[@]}" ;;
  compare)
    for e in Dioxin Permethrin; do $PY "$SCRIPTS/04_compare.py" "$OUT/$e"; done ;;
  all)
    run_sets "${WITHIN[@]}" "${BETWEEN[@]}"
    for e in Dioxin Permethrin; do $PY "$SCRIPTS/04_compare.py" "$OUT/$e"; done ;;
  robustfig)
    for e in Dioxin Permethrin; do $PY "$SCRIPTS/05_robustness_figure.py" "$BASE/$e" "$OUT/$e"; done ;;
  *) echo "unknown mode '$MODE' (check | within | between | compare | all | robustfig)"; exit 1 ;;
esac
