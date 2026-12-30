#!/usr/bin/env bash
# Public replay of the released copies. No references to the private ZIP or branches required.
set -euo pipefail
umask 077
export TZ=Australia/Perth PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
here=$(cd "$(dirname "$0")" && pwd)
export R=$(cd "$here/../.." && pwd)
export F="$R/round-05" U="$R/round-05/stage-19" V="$R/round-05/stage-18" B="$R/round-05/stage-19/codex"
export P="$here/codex" N="$here/neon" O="$here/cross-review" N0=20bda5be606ae3d6e49eae189e39f145d35651c4
cd "$R"
for seal in "$N"/seal_*.txt;do sha256sum --quiet -c "$seal";done
(cd "$P";sha256sum --quiet -c MANIFEST.sha256; bash rerun.sh --verify; python3 check_inputs.py;cmp "$R/TASK-05-20.md" records/TASK-05-20.md;cmp "$R/TASK-05-20.en.md" records/TASK-05-20.en.md)
(cd "$O";sha256sum --quiet -c MANIFEST.sha256; python3 verify_review.py)
python3 - <<'PY'
from pathlib import Path
import os,csv,hashlib
r=Path(os.environ['R'])
x=list(csv.DictReader((Path(os.environ['O'])/'inventory.csv').open()))
for a in x:
    p=r/a['path']
    assert p.is_file() and hashlib.sha256(p.read_bytes()).hexdigest()==a['sha'],p
print('Both released archives match the inventory',len(x))
PY
case "${1:---verify}" in
 --verify) exit 0 ;;
 --tables|--full) ;;
 *) echo "Choose --verify, --tables or --full" >&2; exit 2 ;;
esac
: "${CACHE12:?original ephemeris}" "${CACHE15:?extended ephemeris}"
export PYTHONPATH="$B" CACHE12 CACHE15
git -C "$R" diff --quiet "$N0" -- round-05/stage-20/neon round-05/stage-{18,19} round-05/stage-{12,15}/shared
(cd "$B"; bash audit.sh)
python3 - "$1" <<'PY'
import os,sys,tempfile,subprocess as sp,shutil
from pathlib import Path
s=Path(os.environ['O'])
with tempfile.TemporaryDirectory(prefix='r5-20-')as tmp:
    w=Path(tmp);t=w/'tables';t.mkdir()
    os.environ.update(W=str(w),WORK19=str(w),XDG_CACHE_HOME=str(w/'cache'),MPLCONFIGDIR=str(w/'mpl'),O=str(t))
    for pat in ['*.py','*.sh']:
        for p in s.glob(pat):shutil.copyfile(p,t/p.name)
    def run(*args):sp.run(args,cwd=t,check=True)
    run('bash','build.sh')
    for tag in ('field','corrections','methods','timing','balance','tables','textaudit','phase','bounds','sensitivity'):
        run(sys.executable,tag+'.py')
    if sys.argv[1]=='--full':
        for tag in ('old_replay','replay20','replay_roundtrip','consolidate'):run(sys.executable,tag+'.py')
    import csv
    with open(t/'table_audit.csv') as h:assert all(float(x['scaled'])<1e-8 and int(x['missing'])==0 for x in csv.DictReader(h))
    with open(t/'B2_matches.csv')as h:
        a=list(csv.DictReader(h));assert len(a)==552 and all(x['near_same']==x['phase_same']=='True'for x in a)
    with open(t/'B2_verdict.csv')as h:
        v=list(csv.DictReader(h));assert len(v)==184 and sum(r['decision']=='mixed'for r in v)==176
    print('Public cross-review checks passed')
PY
if [ "$1" = --full ];then bash "$P/rerun.sh" --full;fi
