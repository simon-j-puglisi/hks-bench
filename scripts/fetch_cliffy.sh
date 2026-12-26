#!/bin/bash -l
# LOGIN NODE. Downloads Cliffy, its libraries and CMake 3.28.4. Compiles nothing. Deletes nothing.
set -euo pipefail
HKSB_REPO=$(cd "$(dirname "$0")/.." && pwd); source "$HKSB_REPO/scripts/env.sh"
header fetch_cliffy
if [ -f "$HKSB_TOOLS/fetch.ok" ]; then echo "already fetched"; echo FETCH_DONE; exit 0; fi
[ ! -e "$HKSB_TOOLS" ] || die "$HKSB_TOOLS exists from an unfinished fetch; move it aside and rerun"
load_gcc
mkdir -p "$HKSB_TOOLS"; cd "$HKSB_TOOLS"
python3 -m venv venv; venv/bin/pip install -q cmake==3.28.4
venv/bin/cmake --version | head -1
git clone -q https://github.com/oma219/cliffy cliffy
git -C cliffy checkout -q $CLIFFY_COMMIT
printf '#!/bin/sh\nexec "%s" -include cstdint "$@"\n' "$(command -v g++)" > gxx; chmod +x gxx
mkdir "$CLIFFY_BUILD"
venv/bin/cmake -S cliffy -B "$CLIFFY_BUILD" -DCMAKE_C_COMPILER="$(command -v gcc)" -DCMAKE_CXX_COMPILER="$HKSB_TOOLS/gxx" > configure.log 2>&1 \
  || { tail -30 configure.log; die "configure failed"; }
touch fetch.ok
echo FETCH_DONE
