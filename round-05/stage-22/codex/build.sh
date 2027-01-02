#!/usr/bin/env bash
set -euo pipefail
(cd "$P"; bash build.sh)
python3 - <<'PY'
from pathlib import Path
import re,os
root=Path(os.environ['WORK19'])
s=(root/'phase.cpp').read_text()
h=s.index('static inline int flow(')
s=s[:h]+re.sub(r'\b24\b','36',s[h:])
s=s.replace('int stage21(','int stage22(').replace('five contiguous','eight contiguous')
s=s.replace('    D b[4];','    for(int i=0;i<36;i++)if(!std::isfinite(p[i]))return 2;\n    D b[4];')
s=s.replace('    return 0;\n}\nextern','    for(int i=0;i<36;i++)if(!std::isfinite(out[i]))return 2;\n    return 0;\n}\nextern')
assert 'j<36;j+=4' in s and 'dense+36*' in s and 'k[12][36]' in s and 'std::isfinite(out[i])'in s
(root/'four.cpp').write_text(s)
PY
g++ -std=c++17 -O3 -march=native -fno-math-errno -ffp-contract=off -fno-fast-math -Wall -Wextra -shared -fPIC -I"$R/round-05/stage-12/shared" -I"$R/round-05/stage-18/codex/src" "$WORK19/four.cpp" -o "$WORK19/four.so"
