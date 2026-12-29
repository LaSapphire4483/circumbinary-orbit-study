#!/bin/bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export P=$S OLD=$F/stage-14/neon C=$ARCH15 N=$N15
mkdir -p "$F/stage-8/neon/src" "$L/audit15"
f=round-05/stage-8/neon/src/hansen_s8_L20.h
git -C "$R" show "$T:$f" > "$P/$f"
sh "$EP12/compile.sh" -shared -fPIC -I"$EP12" "$C/src/stage.c" -o "$L/ck.so"
sh "$EP12/compile.sh" -shared -fPIC "$N/src/extended_rk8_s15b.c" -o "$L/nk.so"
sh "$EP12/compile.sh" -shared -fPIC "$F/stage-16/neon/src/rk8_s16b.c" -o "$L/n16.so"
cp "$A"/{base,measurements,replay,joint,pairs,refine}.py "$L/audit15/"
export Q=$L/audit15 A=$F/stage-14/cross-review
cd "$Q"
python -u -c 'from replay import *;testprobes();gradients()'
python -u measurements.py
python -u joint.py
python -u pairs.py
python -u refine.py
for g in B-cadence B-events B-boundaries B-visits B-separation post-late post-events post-cadence post-visits;do cmp "$g.csv" "$F/stage-15/cross-review/$g.csv";echo "$g exact";done
