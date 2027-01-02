#!/usr/bin/env bash
set -euo pipefail
: "${R:?pinned repository}" "${WORK19:?scratch}"
# Keep the verified field, matrix layout, Kahan operation order and all RK stages exactly.
(cd "$R/round-05/stage-19/codex"; bash build.sh)
python3 - <<'PY'
import os
from pathlib import Path
s=(Path(os.environ['R'])/'round-05/stage-19/codex/tangent.cpp').read_text()
before=s.index('            double rem=1.;')
after=s.index('            std::fill(r,r+24',before)
s=s[:before]+'''            double x=(i+C[j])/n;
            auto taper=[](double u){return u<=.45?0.:u>=.55?1.:.5*(1.-cos(M_PI*((u-.45)/.10)));};
            double y0=seg==0?taper(x):1.;
            double y10=seg<10?0.:(seg==10?taper(x):1.);
            double rem=arm==33?y0-y10:(arm==34?y10:(arm/32.)*y0);
'''+s[after:]
s=s.replace('int integrate(const Cell*g,int n,int mode,int first,int m,','int stage21(const Cell*g,int n,int arm,int seg,int m,')
s=s[:s.index('    if(n<=0')]+'''    int mode=2;
'''+s[s.index('    if(n<=0'):]
s=s.replace('    return flow(q,bg,mode,1.,p,audit)?14:0;', '''    double end=arm==33?(seg<10?1.:0.):(arm==34?(seg<10?0.:1.):arm/32.);
    return flow(q,bg,mode,end,p,audit)?14:0;''')
assert 'int stage21('in s and 'int first'not in s and 'double y10='in s
(Path(os.environ['WORK19'])/'phase.cpp').write_text(s)
PY
g++ -std=c++17 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra -shared -fPIC -I"$R/round-05/stage-12/shared" -I"$R/round-05/stage-18/codex/src" "$WORK19/phase.cpp" -o "$WORK19/phase.so"
