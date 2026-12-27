#!/bin/bash -l
#SBATCH -c 32
#SBATCH --mem=96G
# One CHM13 index, one query genome (HG002), two more label sets: repeat class and satellite class, at several k.
# Uses the base index and the unpacked HG002 from the fallback run, and only reads them.
# Every stage is skipped if its output exists, so a stopped job can be resubmitted.
set -euo pipefail
HKSB_REPO=${HKSB_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}; [ -f "$HKSB_REPO/scripts/env.sh" ] || { echo "submit from the hks-bench checkout"; exit 1; }
source "$HKSB_REPO/scripts/env.sh"
header labelsets
T=${SLURM_CPUS_PER_TASK:-4}; KS=${HKSB_KS:-63 47 31 21}
FB=$HKSB_RUNS/fallback; BASE=$FB/chm13.hksb; QN=$FB/contigs; Q=$HKSB_DATA/hg002v1.1.fasta; REF=$HKSB_DATA/chm13v2.0.fa.gz
for f in "$HKSI" "$PIECES" "$SCORE" "$BASE" "$QN" "$Q" "$REF"; do [ -s "$f" ] || die "missing $f"; done
R=$HKSB_RUNS/labelsets; mkdir -p "$R"
tm() { python3 "$HKSB_REPO/scripts/timeit.py" "$R/time.tsv" "$@"; }
declare -A REFANN=([repeat]="$ANNOT/chm13v2.0_RepeatMasker_4.1.2p1.2022Apr14.bed" [region]="$ANNOT/chm13v2.0_censat_v2.1.bed")
declare -A QANN=([repeat]="$ANNOT/hg002v1.1.maternal.bb $ANNOT/hg002v1.1.paternal.bb" [region]="$ANNOT/hg002v1.1.cenSatv2.0.noheader.bed")
for set in region repeat; do
  D=$R/$set; mkdir -p "$D/bed" "$D/res"; H=$HKSB_REPO/data/${set}_tree.txt
  for role in ref query; do
    [ -f "$D/$role.bed" ] && continue
    if [ $role = ref ]; then G=$REF; read -ra F <<< "${REFANN[$set]}"; else G=$Q; read -ra F <<< "${QANN[$set]}"; fi
    echo "--- $set $role"
    tm "partition_${set}_$role" python3 "$HKSB_REPO/scripts/make_partition.py" $set $role "$G" "$D/$role.bed" "${F[@]}" | tee "$D/partition_$role.log"
    [ -f "$D/$role.bed" ] || die "partition $set $role failed"
  done
  python3 - "$D" "${HKSB_ANYSIZE:-0}" <<'P'
import sys
d, loose = sys.argv[1:]
r, q = [{l.split('\t')[1]: float(l.split('\t')[2]) for l in open('%s/partition_%s.log' % (d, x)) if l.startswith('share\t')} for x in ('ref', 'query')]
bad = [l for l in r if r[l] > 1 and not .6 < q.get(l, 0) / r[l] < 1.7]
if bad and loose != '1': sys.exit('CHM13 and HG002 annotation differ too much for: ' + ' '.join(bad))
print('annotation shares of CHM13 and HG002 are comparable')
P
  if [ ! -f "$D/labels.hksf" ]; then
    awk 'NR==FNR{p[$2]=1; next} !($1 in p){print $1}' "$H" "$H" > "$D/names"
    X=$(mktemp -d "$D/tmp.XXXX")
    zcat "$REF" > "$X/genome.fna"
    tm "pieces_$set" "$PIECES" "$X/genome.fna" "$D/ref.bed" "$D/names" 63 "$X" > "$D/pieces.log" || die "cutting $set failed"
    awk -v d="$X" '{print d "/" NR-1 ".fna"}' "$D/names" > "$D/files"
    tm "add_features_$set" "$HKSI" add-feature-set -i "$BASE" -o "$D/part.hksf" --feature-file-list "$D/files" --feature-names "$D/names" \
      --feature-hierarchy "$H" --feature-set-name $set --forward-only --variable-k-support -t "$T" 2> "$D/add_features.log" || { tail -20 "$D/add_features.log"; die "add-feature-set $set failed"; }
    mv "$D/part.hksf" "$D/labels.hksf"
    case "${X:?}" in "$D"/tmp.*) rm -f -- "$X"/*.fna; rmdir "$X";; esac
  fi
  for k in $KS; do
    if [ ! -f "$D/bed/k$k.bed" ]; then
      tm "lookup_${set}_k$k" "$HKSI" lookup -q "$Q" -i "$BASE" --feature-set-file "$D/labels.hksf" -k "$k" --report-misses --no-header -t "$T" -o "$D/bed/part.k$k" 2> "$D/lookup_k$k.log" || { tail -20 "$D/lookup_k$k.log"; die "lookup $set k=$k failed"; }
      mv "$D/bed/part.k$k" "$D/bed/k$k.bed"
    fi
    if [ ! -f "$D/bed/k$k.smooth.bed" ]; then
      tm "smooth_${set}_k$k" "$HKSI" smooth --feature-hierarchy "$H" -i "$D/bed/k$k.bed" -o "$D/bed/part.k$k.smooth" --no-header -t 8 2> "$D/smooth_k$k.log" || { tail -20 "$D/smooth_k$k.log"; die "smoothing $set k=$k failed"; }
      mv "$D/bed/part.k$k.smooth" "$D/bed/k$k.smooth.bed"
    fi
    for n in k$k k$k.smooth; do
      [ -f "$D/res/$n.tsv" ] && continue
      "$SCORE" "$H" "$QN" "$D/query.bed" "$k" "$D/bed/$n.bed" "$set.$n" > "$D/res/$n.part" || die "scoring $set $n failed"
      grep -q SCORE_DONE "$D/res/$n.part" || die "scoring $set $n is incomplete"
      mv "$D/res/$n.part" "$D/res/$n.tsv"
    done
  done
done
cat "$R"/*/res/*.tsv > "$R/summary.tsv"; du -sh "$R"; grep -P '\ttotal\t' "$R/summary.tsv"
echo LABELSETS_DONE
