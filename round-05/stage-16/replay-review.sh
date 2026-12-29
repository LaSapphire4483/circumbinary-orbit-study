#!/bin/bash
# Replay from the public archive without the private Codex ZIP.
set -euo pipefail
umask 077
export NE=a92831e681a2f7d93694b58c54fab37e6c364f30 TZ=Australia/Perth PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export T=ccce8ca87a81edeeb81a44cced9f714cdd3eb660 U=111a2c243dca266a6d5522a8553fbe8ad7b1594b V=337ed28d67defa6916af228b1fb5c2c0f7af81ff J=0f44da8f7eff33beaa0211d6682cd51139d742e8 E=000178551c697b1a21dbeb848aca9b652df75955 B=a35549379032b595c63001aee2b26def98cdc4ad
here=$(cd "$(dirname "$0")" && pwd)
export R=$(git -C "$here" rev-parse --show-toplevel)
export PUBLIC_C="$here/codex"
(cd "$PUBLIC_C" && sha256sum --quiet -c MANIFEST.sha256)
export CACHE12=${CACHE12:-/workspace/r12-tmp/cells} CACHE15=${CACHE15:-/workspace/r15-tmp/cells}
src="$here/cross-review"
(cd "$src" && sha256sum --quiet -c MANIFEST.sha256)
parent=$(mktemp -d)
export D="$parent/stage16"
export S=$D/snapshot Q=$D/review L=$D/work
export F=$S/round-05 C=$S/round-05/stage-16/codex N=$S/round-05/stage-16/neon A=$S/round-05/stage-15/cross-review EP12=$S/round-05/stage-12/shared EP15=$S/round-05/stage-15/shared SRC14=$S/round-05/stage-14/codex ARCH15=$S/round-05/stage-15/codex N15=$S/round-05/stage-15/neon MPLCONFIGDIR=$L/mpl XDG_CACHE_HOME=$L/cache
echo "Scratch directory $D"
set -euo pipefail
test ! -e "$D"
git -C "$R" cat-file -e "$NE:round-05/stage-16/neon/seal_final.txt"
mkdir -m 700 "$D" "$Q" "$S" "$L"
(
for sp in "$T:TASK-05-16.md" "$T:TASK-05-16.en.md" "$V:round-05/stage-16/shared" "$NE:round-05/stage-16/neon" "$U:round-05/stage-15" "$U:round-05/stage-14" "$E:round-05/stage-12/shared";do
    src=${sp%%:*};f=${sp#*:}
    git -C "$R" ls-tree -r "$src" -- "$f" | awk '($1!="100644" && $1!="100755"){bad=1}END{exit bad}'
    git -C "$R" archive --format=tar "$src" -- "$f" | tar -xf - -C "$S"
    printf "%s %s\n" "$src" "$f"
done
python - <<'PY'
from pathlib import Path
import os,shutil
src,dst=(Path(os.environ[key]) for key in ['PUBLIC_C','C'])
for f in ['MANIFEST.sha256']+[r.split(maxsplit=1)[1] for r in (src/'MANIFEST.sha256').read_text().splitlines()]:
    assert not Path(f).is_absolute() and '..' not in Path(f).parts
    (dst/f).parent.mkdir(exist_ok=True,parents=True)
    shutil.copyfile(src/f,dst/f)
print('Archived Codex',os.environ['J'])
PY
for p in "$C" "$F/stage-16/shared" "$ARCH15" "$SRC14" "$A" "$EP12" "$EP15";do
(cd "$p";sha256sum --quiet -c MANIFEST.sha256; wc -l MANIFEST.sha256)
done
(cd "$F/stage-16/shared";python verify.py)
) > "$Q/restore.log"

cp "$src"/*.py "$src"/*.sh "$src"/methods.txt "$src"/review.*.md "$Q"
cd "$Q"
mkdir figures
python integrity.py > integrity.log
if [ "${1:-}" = --verify ];then echo "All pinned source manifests verified";exit 0;fi
bash legacy.sh >legacy.log 2>&1
bash extra.sh >extra.log 2>&1
for name in spot rescore matrix a_check b_check tables figures offline final_test;do python -u "$name.py";done
for x in "$src"/*.csv;do cmp "$x" "$Q/$(basename "$x")";done
echo "All archived CSV outputs reproduced"
