#!/bin/bash -l
# LOGIN NODE. Downloads repeat and satellite annotation of CHM13 v2.0 and HG002 v1.1 (1.0 GB), checks the sizes and shows
# the formats. Deletes nothing.
set -euo pipefail
HKSB_REPO=$(cd "$(dirname "$0")/.." && pwd); source "$HKSB_REPO/scripts/env.sh"
header fetch_labelsets
U=${HKSB_S3:-https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T}; mkdir -p "$ANNOT"; cd "$ANNOT"
H=HG002/assemblies/annotation; C=CHM13/assemblies/annotation
while read -r size path; do
  f=${path##*/}; [ "$f" != README.txt ] || f=hg002_repeatmasker_README.txt
  if [ ! -f "$f" ]; then
    curl -fsS --retry 3 -o "$f.part" "$U/$path" || die "download of $path failed"
    [ "${HKSB_ANYSIZE:-0}" = 1 ] || [ "$(stat -c %s "$f.part")" = "$size" ] || die "$f has the wrong size, see $ANNOT/$f.part"
    mv "$f.part" "$f"
  fi
  echo "$(stat -c %s "$f") $f"
done <<L
342862439 $C/chm13v2.0_RepeatMasker_4.1.2p1.2022Apr14.bed
194651 $C/chm13v2.0_censat_v2.1.bed
355102813 $H/repeatmasker/hg002v1.1.maternal.bb
341829410 $H/repeatmasker/hg002v1.1.paternal.bb
3911 $H/repeatmasker/README.txt
487232 $H/centromere/hg002v1.1_v2.0/hg002v1.1.cenSatv2.0.noheader.bed
L
P=$HKSB_REPO/scripts/make_partition.py; ok=1
echo "--- satellites, CHM13"; python3 "$P" tally region chm13v2.0_censat_v2.1.bed || ok=0
echo "--- satellites, HG002"; python3 "$P" tally region hg002v1.1.cenSatv2.0.noheader.bed || ok=0
echo "--- repeats, HG002"; for h in maternal paternal; do python3 "$P" show hg002v1.1.$h.bb | cut -c1-300 || ok=0; done
echo "--- README"; cat hg002_repeatmasker_README.txt; echo
[ $ok = 1 ] || die "the annotation is not as expected; do not submit yet"
echo LABELSETS_FETCH_DONE
