#!/bin/bash -l
#SBATCH -c 16
#SBATCH --mem=96G
# Microbial experiment. usage: sbatch ... scripts/micro.sh NAME TARGET CAP READS_PER_GROUP
# Every stage is skipped if its output exists, so a stopped job can be resubmitted.
set -euo pipefail
NAME=${1:?name}; TARGET=${2:?target}; CAP=${3:?cap}; READS=${4:?reads}; LEN=150; ERR=0.005; SEED=1
HKSB_REPO=${HKSB_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}; [ -f "$HKSB_REPO/scripts/env.sh" ] || { echo "submit from the hks-bench checkout"; exit 1; }
source "$HKSB_REPO/scripts/env.sh"
header micro "$@"
T=${SLURM_CPUS_PER_TASK:-4}; D=$HKSB_RUNS/micro/$NAME; mkdir -p "$D/res"; cd "$D"
[ -x "$HKS" ] || die "HKS is not built, run scripts/build_hks.sh"
[ -x "$KRAKEN_BIN/kraken2" ] || die "no kraken2 in $KRAKEN_BIN"
[ -f "$HUMGUT_TSV" ] && [ -d "$HUMGUT_FNA" ] || die "HumGut not found"
[ -x "$READRULE" ] || { rustc -O --edition 2021 -o "$READRULE.part" "$HKSB_REPO/src/readrule.rs"; mv "$READRULE.part" "$READRULE"; }
"$KRAKEN_BIN/kraken2" --version | head -1
tm() { python3 "$HKSB_REPO/scripts/timeit.py" "$D/time.tsv" "$@"; }

if [ ! -f prepare.ok ]; then
  python3 "$HKSB_REPO/scripts/select_genomes.py" "$HUMGUT_TSV" "$HUMGUT_FNA" sel "$TARGET" "$CAP" "$SEED" > select.log
  python3 "$HKSB_REPO/scripts/prepare_micro.py" sel "$HUMGUT_FNA" "$D" "$READS" "$LEN" "$ERR" "$SEED" > prepare.log
  touch prepare.ok
fi
cat select.log prepare.log
if [ ! -f idx.hksb ]; then
  TMPB=$(mktemp -d "$D/tmp.XXXX")
  tm hks_build_base "$HKS" build-base -s 63 --input-file-list files -o part.hksb --external-memory "$TMPB" --mem-gigas 32 -t "$T" 2> build_base.log || { tail -20 build_base.log; die "build-base failed"; }
  mv part.hksb idx.hksb; rmdir "$TMPB" 2>/dev/null || echo "note: files left in $TMPB"
fi
if [ ! -f idx.hksf ]; then
  tm hks_add_features "$HKS" add-feature-set -i idx.hksb -o part.hksf --feature-file-list files --feature-names sel/species.txt \
    --feature-hierarchy sel/tree.txt --feature-set-name species --variable-k-support -t "$T" 2> add_features.log || { tail -20 add_features.log; die "add-feature-set failed"; }
  mv part.hksf idx.hksf
fi
for k in 63 31 21; do
  [ -f "k$k.bed" ] && continue
  tm "hks_lookup_k$k" "$HKS" lookup -q reads.fa -i idx.hksb --feature-set-file idx.hksf -k "$k" --report-misses --no-header -t "$T" -o "part.k$k" 2> "lookup_k$k.log" || { tail -20 "lookup_k$k.log"; die "lookup k=$k failed"; }
  mv "part.k$k" "k$k.bed"
done
kdb() { # NAME K M SPACES
  local db=$D/kdb_$1
  if [ ! -f "$db.ok" ]; then
    [ ! -e "$db" ] || die "$db is left from an unfinished build; move it aside and resubmit"
    mkdir "$db"; cp -r taxonomy "$db/taxonomy"
    while read -r f; do PATH=$KRAKEN_BIN:$PATH kraken2-build --no-masking --add-to-library "$f" --db "$db"; done < files > "kdb_$1.log" 2>&1 || { tail -20 "kdb_$1.log"; die "adding to $db failed"; }
    PATH=$KRAKEN_BIN:$PATH tm "kraken_build_$1" kraken2-build --build --db "$db" --kmer-len "$2" --minimizer-len "$3" --minimizer-spaces "$4" --threads "$T" >> "kdb_$1.log" 2>&1 || { tail -20 "kdb_$1.log"; die "building $db failed"; }
    touch "$db.ok"
  fi
  if [ ! -f "kraken_$1.out" ]; then
    PATH=$KRAKEN_BIN:$PATH tm "kraken_query_$1" kraken2 --db "$db" --threads "$T" --minimum-hit-groups "$5" --output "part.kraken_$1" reads.fa 2> "kraken_$1.log" || { tail -20 "kraken_$1.log"; die "kraken2 $1 failed"; }
    mv "part.kraken_$1" "kraken_$1.out"
  fi
}
kdb default 35 31 7 2
kdb exact 31 31 0 0
score() { local n=$1; shift; "$READRULE" sel/tree.txt taxids.tsv truth.tsv "$LEN" "$n" "$@" > "res/$n.part"; tail -1 "res/$n.part" | grep -q READRULE_DONE || die "scoring $n is incomplete"; mv "res/$n.part" "res/$n.tsv"; }
score hks63 hks 63:k63.bed; score hks31 hks 31:k31.bed; score hks21 hks 21:k21.bed
score hks63-31 hks 63:k63.bed 31:k31.bed; score hks63-31-21 hks 63:k63.bed 31:k31.bed 21:k21.bed; score hks31-21 hks 31:k31.bed 21:k21.bed
score kraken_default kraken 35 kraken_default.out; score kraken_exact kraken 31 kraken_exact.out
score labels_k31 compare 31 k31.bed kraken_exact.out
cat res/*.tsv > summary.tsv
{ ls -l idx.hksb idx.hksf kdb_*/hash.k2d | awk '{print "size_bytes", $5, $9}'; } | tee sizes.txt
grep -E 'share=0\.(00|10|50)|own_call|kmers' summary.tsv
echo MICRO_DONE
