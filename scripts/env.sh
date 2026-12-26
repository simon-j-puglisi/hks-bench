# Sourced by every script. Override any path by exporting the HKSB_* variable.
export LC_ALL=C
HKSB_DATA=${HKSB_DATA:-$HOME/proj/hks-bench-data}
HKSB_TOOLS=${HKSB_TOOLS:-$HOME/proj/hks-bench-tools}
HKSB_RUNS=${HKSB_RUNS:-$HOME/proj/hks-bench-runs}
HKSB_SUMS=${HKSB_SUMS:-$HKSB_REPO/data/chm13_chromosomes.sha1}
CLIFFY_COMMIT=3763529
CLIFFY_BUILD=$HKSB_TOOLS/cliffy-build
die() { echo "ERROR: $*" >&2; exit 1; }
load_gcc() {
  module load GCC/14.3.0 || die "cannot load GCC/14.3.0"
  case "$(g++ -dumpversion)" in 14*) ;; *) die "need g++ 14, found $(g++ --version | head -1)";; esac
}
header() { echo "== $* | host $(hostname) | $(date '+%F %T') | scripts $(cat "$HKSB_REPO/scripts/VERSION")"; }
