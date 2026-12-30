#!/bin/bash
set -euo pipefail
export B=$R/round-05/stage-19/codex
(cd "$B"; bash build.sh)
python3 - <<'PY'
import os
from pathlib import Path
s=(Path(os.environ['B'])/'tangent.cpp').read_text().split('extern "C"')[0]
assert s.count('double *audit){')==1 and s.count('out[i]=z[i].v;')==1
s=s.replace('double *audit){','double *audit,double *J){').replace('out[i]=z[i].v;', 'out[i]=z[i].v; if(J)memcpy(J+4*i,&z[i].d,4*sizeof(double));')
(Path(os.environ['WORK19'])/'field20.h').write_text(s)
PY
g++ -std=c++17 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra -shared -fPIC -I"$WORK19" -I"$R/round-05/stage-12/shared" -I"$R/round-05/stage-18/codex/src" propagate.cpp -o "$WORK19/split.so"
