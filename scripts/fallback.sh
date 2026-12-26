#!/bin/bash -l
#SBATCH -C c8
#SBATCH -c 32
#SBATCH --mem=128G
# Fallback experiment: HG002 labelled against CHM13 at several k, alone and combined, before and after smoothing.
# Every stage is skipped if its output exists, so a stopped job can be resubmitted.
set -euo pipefail
HKSB_REPO=${HKSB_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}; [ -f "$HKSB_REPO/scripts/env.sh" ] || { echo "submit from the hks-bench checkout"; exit 1; }
source "$HKSB_REPO/scripts/env.sh"
header fallback
T=${SLURM_CPUS_PER_TASK:-4}; KS=${HKSB_KS:-63 47 31 21}; read -ra LADDERS <<< "${HKSB_LADDERS:-63,31 63,47,31 63,47,31,21}"
[ -x "$HKS" ] && [ -x "$LADDER" ] || die "HKS or the evaluator is not built"
D=$HKSB_RUNS/fallback; mkdir -p "$D/bed" "$D/res"; H=$HKSB_REPO/data/chromosome_tree.txt
tm() { python3 "$HKSB_REPO/scripts/timeit.py" "$D/time.tsv" "$@"; }

split_chm13
if [ ! -f "$D/chm13.hksf" ]; then
  while IFS=$'\t' read -r name file; do echo "$CHROMS/$file"; done < "$HKSB_REPO/data/order_all.tsv" > "$D/files"
  cut -f1 "$HKSB_REPO/data/order_all.tsv" > "$D/names"
  if [ ! -f "$D/chm13.hksb" ]; then
    TMPB=$(mktemp -d "$D/tmp.XXXX")
    tm build_base "$HKS" build-base -s 63 --input-file-list "$D/files" -o "$D/part.hksb" --external-memory "$TMPB" --mem-gigas 32 -t "$T" 2> "$D/build_base.log" || { tail -20 "$D/build_base.log"; die "build-base failed"; }
    mv "$D/part.hksb" "$D/chm13.hksb"; rmdir "$TMPB" 2>/dev/null || echo "note: files left in $TMPB"
  fi
  tm add_features "$HKS" add-feature-set -i "$D/chm13.hksb" -o "$D/part.hksf" --feature-file-list "$D/files" --feature-names "$D/names" \
    --feature-hierarchy "$H" --feature-set-name chromosome --variable-k-support -t "$T" 2> "$D/add_features.log" || { tail -20 "$D/add_features.log"; die "add-feature-set failed"; }
  mv "$D/part.hksf" "$D/chm13.hksf"
fi
Q=$HKSB_DATA/hg002v1.1.fasta
[ -f "$Q" ] || { zcat "$Q.gz" > "$Q.part"; mv "$Q.part" "$Q"; }
[ -f "$D/contigs" ] || { grep '^>' "$Q" | sed 's/^>//' > "$D/contigs.part"; mv "$D/contigs.part" "$D/contigs"; }
echo "query sequences: $(wc -l < "$D/contigs")"

for k in $KS; do
  [ -f "$D/bed/k$k.bed" ] && continue
  tm "lookup_k$k" "$HKS" lookup -q "$Q" -i "$D/chm13.hksb" --feature-set-file "$D/chm13.hksf" -k "$k" --report-misses --no-header -t "$T" -o "$D/bed/part.k$k" 2> "$D/lookup_k$k.log" || { tail -20 "$D/lookup_k$k.log"; die "lookup k=$k failed"; }
  mv "$D/bed/part.k$k" "$D/bed/k$k.bed"
done
score() { # NAME OUT K:FILE...
  local n=$1 o=$2; shift 2; [ -f "$D/res/$n.tsv" ] && return 0
  tm "score_$n" "$LADDER" "$H" "$D/contigs" "$o" "$n" "$@" > "$D/res/$n.part" || die "scoring $n failed"
  grep -q "LADDER_DONE" "$D/res/$n.part" || die "scoring $n is incomplete"
  [ "$o" = - ] || mv "$o" "$D/bed/$n.bed"
  mv "$D/res/$n.part" "$D/res/$n.tsv"
}
smooth_score() { # NAME BED
  if [ ! -f "$D/bed/$1.smooth.bed" ]; then
    tm "smooth_$1" "$HKS" smooth --feature-hierarchy "$H" -i "$2" -o "$D/bed/part.$1.smooth" --no-header -t "${HKSB_SMOOTH_T:-8}" 2> "$D/smooth_$1.log" || { tail -20 "$D/smooth_$1.log"; die "smoothing $1 failed"; }
    mv "$D/bed/part.$1.smooth" "$D/bed/$1.smooth.bed"
  fi
  score "$1.smooth" - "$1:$D/bed/$1.smooth.bed"
}
for k in $KS; do score "k$k" - "$k:$D/bed/k$k.bed"; smooth_score "k$k" "$D/bed/k$k.bed"; done
for l in "${LADDERS[@]}"; do
  n=k${l//,/-}; args=(); for k in ${l//,/ }; do args+=("$k:$D/bed/k$k.bed"); done
  score "$n" "$D/bed/part.$n" "${args[@]}"
  smooth_score "$n" "$D/bed/$n.bed"
done
{ grep -hP '\ttotal\t' "$D"/res/*.tsv; grep -hP '\t(share_from_k\d+|from_k\d+|ancestor_violations|sequences|excluded_contig)\t' "$D"/res/*.tsv; } > "$D/summary.tsv"
du -sh "$D"; cat "$D/summary.tsv"
echo FALLBACK_DONE
