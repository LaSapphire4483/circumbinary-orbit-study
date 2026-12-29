#!/bin/sh
# Portable wrapper for the original Stage 15 review. Operate on a fresh copy.
# Supply absolute CACHE12 and CACHE15 as documented in README.md.
set -eu
umask 077
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 TZ=Australia/Perth
here=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
export R=$(git -C "$here" rev-parse --show-toplevel)
export T=1b39e68e17eb425d3192651a5996d4b54da85c52 V=4e5ed08a15e244f899d3ddb36bd0a149cb24d8d5
export B=a35549379032b595c63001aee2b26def98cdc4ad G=f3e5d251cedc7440e646f3bd9bd6ea2f3d45e299 E=000178551c697b1a21dbeb848aca9b652df75955
D=$(mktemp -d); export D
export P="$D/snapshot" Q="$D/review" L="$D/work"
export EP12="$P/round-05/stage-12/shared" EP15="$P/round-05/stage-15/shared" SRC14="$P/round-05/stage-14/codex" OLD="$P/round-05/stage-14/neon" C="$P/round-05/stage-15/codex" N="$P/round-05/stage-15/neon" A="$P/round-05/stage-14/cross-review" MPLCONFIGDIR="$L/mpl" XDG_CACHE_HOME="$L/cache"
mkdir "$P" "$Q" "$L"
echo "Output directory $Q"
(cd "$here/cross-review" && sha256sum --quiet -c MANIFEST.sha256)
(cd "$here/codex" && sha256sum --quiet -c MANIFEST.sha256)
cp "$here"/cross-review/*.py "$here"/cross-review/*.sh "$here"/cross-review/review.*.md "$here"/cross-review/methods.txt "$Q/"
cd "$Q"
for spec in "$V:round-05/stage-15/neon" "$G:round-05/stage-14" "$E:round-05/stage-12/shared" "$B:round-05/stage-15/shared" "$T:TASK-05-15.md"
do
    git -C "$R" archive "${spec%%:*}" -- "${spec#*:}" > "$L/snapshot.tar"
    tar -xf "$L/snapshot.tar" -C "$P"
done
mkdir -p "$C"
python - "$here/codex" "$C" <<'PY'
from pathlib import Path
import sys,shutil
src,dst=map(Path,sys.argv[1:])
for n in ['MANIFEST.sha256']+[r.split(maxsplit=1)[1] for r in (src/'MANIFEST.sha256').read_text().splitlines()]:
    assert '..' not in Path(n).parts and not Path(n).is_absolute()
    (dst/n).parent.mkdir(exist_ok=True,parents=True)
    shutil.copyfile(src/n,dst/n)
PY
python integrity.py
if [ "${1:-}" = --verify ]; then exit 0; fi
: "${CACHE12:?set CACHE12 to an absolute cache directory}" "${CACHE15:?set CACHE15 to an absolute cache directory}"
sh prepare.sh
for script in replay measurements fixcheck joint pairs refine validate figure offline verify_review
do python -u "$script.py"; done
echo "Final reading copies in $Q"
