# Sourced by every script. Override any path by exporting the HKSB_* variable.
export LC_ALL=C
HKSB_DATA=${HKSB_DATA:-$HOME/proj/hks-bench-data}
HKSB_TOOLS=${HKSB_TOOLS:-$HOME/proj/hks-bench-tools}
HKSB_RUNS=${HKSB_RUNS:-$HOME/proj/hks-bench-runs}
HKSB_SUMS=${HKSB_SUMS:-$HKSB_REPO/data/chm13_chromosomes.sha1}
CLIFFY_COMMIT=3763529
CLIFFY_BUILD=$HKSB_TOOLS/cliffy-build
HKS_COMMIT=04bbc5260e37ff8874ffd13f4dfe77a52fedd331
HKS_DIR=$HKSB_TOOLS/hks-${HKS_COMMIT:0:7}
HKS=$HKS_DIR/target/release/hks
LADDER=$HKS_DIR/ladder-$(sha1sum "$HKSB_REPO/src/ladder.rs" | cut -c1-8)
CHROMS=$HKSB_DATA/chromosomes
READRULE=$HKS_DIR/readrule-$(sha1sum "$HKSB_REPO/src/readrule.rs" | cut -c1-8)
HUMGUT_TSV=${HKSB_HUMGUT_TSV:-$HOME/proj/HumGut2.tsv}
HUMGUT_FNA=${HKSB_HUMGUT_FNA:-$HOME/proj/pa-bench-data/humgut/fna}
KRAKEN_BIN=${HKSB_KRAKEN_BIN:-$HOME/proj/envs/mc-classifiers/bin}
die() { echo "ERROR: $*" >&2; exit 1; }
load_gcc() {
  module load GCC/14.3.0 || die "cannot load GCC/14.3.0"
  case "$(g++ -dumpversion)" in 14*) ;; *) die "need g++ 14, found $(g++ --version | head -1)";; esac
}
# Splits CHM13 into one file per chromosome, checked against the published checksums. Safe if two jobs try at once.
split_chm13() {
  [ ! -d "$CHROMS" ] || return 0
  local P; P=$(mktemp -d "$HKSB_DATA/chromosomes.part.XXXX")
  zcat "$HKSB_DATA/chm13v2.0.fa.gz" | awk -v d="$P" 'BEGIN{n=0} /^>/{if(o)close(o); o=d "/" n++ ".fna"} {print > o}'
  (cd "$P" && sha1sum -c --quiet "$HKSB_SUMS") || die "chromosome checksums differ, see $P"
  chmod 755 "$P"
  mv -T "$P" "$CHROMS" 2>/dev/null || [ -d "$CHROMS" ] || die "cannot create $CHROMS"
}
header() { echo "== $* | host $(hostname) | $(date '+%F %T') | scripts $(cat "$HKSB_REPO/scripts/VERSION")"; }
ANNOT=$HKSB_DATA/annotation
HKSI_DIR=$HKSB_TOOLS/hks-${HKS_COMMIT:0:7}-intervals-$(sha1sum "$HKSB_REPO/patches/hks-interval-labels.patch" | cut -c1-8)
HKSI=$HKSI_DIR/target/release/hks
PIECES=$HKSI_DIR/pieces-$(sha1sum "$HKSB_REPO/src/pieces.rs" | cut -c1-8)
SCORE=$HKSI_DIR/score_regions-$(sha1sum "$HKSB_REPO/src/score_regions.rs" | cut -c1-8)
KTOOLS=$HKSB_TOOLS/kraken-compare-$(cat "$HKSB_REPO"/src/{kraken_bed,compare_tools}.rs | sha1sum | cut -c1-8)
