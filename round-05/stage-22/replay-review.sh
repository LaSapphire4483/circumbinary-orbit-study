#!/usr/bin/env bash
set -euo pipefail
umask 077
export TZ=Australia/Perth PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cd "$(dirname "$0")/../.."
export R=$PWD P=$PWD Z=$PWD NR=$PWD
export F="$R/round-05"
export B="$F/stage-19/codex" U="$F/stage-21/codex" V="$F/stage-21/cross-review" N21="$F/stage-21/neon"
export E="$F/stage-22/shared" N="$F/stage-22/neon" C="$F/stage-22/codex" REVIEW="$F/stage-22/cross-review"
for list in "$N"/seal_*.txt "$C"/seal_final.txt "$N"/data/b2_frozen_forecast.sha256;do sha256sum --quiet -c "$list";done
(cd "$E";sha256sum --quiet -c MANIFEST.sha256; python3 prepare.py)
bash "$C/replay.sh" --verify
bash "$F/stage-21/replay-review.sh" --verify
(cd "$REVIEW";sha256sum --quiet -c MANIFEST.sha256;python3 check.py)
python3 - <<'PY'
from pathlib import Path
import csv,os,hashlib
s=Path(os.environ['REVIEW'])
a=list(csv.DictReader((s/'inventory.csv').open()))
for r in a:
    p=Path(r['path']);b=p.read_bytes()
    assert len(b)==int(r['size']) and hashlib.sha256(b).hexdigest()==r['sha'],p
assert len(a)==281
print('Stage 22 raw inventory verified',len(a))
PY
case "${1:---verify}" in
--verify) exit 0;;
--tables|--native) ;;
*) echo 'Use --verify, --tables or --native' >&2;exit 2;;
esac
: "${CACHE12:?original ephemeris cache}" "${CACHE15:?extended ephemeris cache}"
export PYTHONPATH="$B"
(cd "$B";bash audit.sh)
python3 - "$1" <<'PY'
from pathlib import Path
import os,sys,subprocess as sp,tempfile,shutil
s=Path(os.environ['REVIEW']);native=sys.argv[1]=='--native'
with tempfile.TemporaryDirectory()as tmp:
    w=Path(tmp);o=w/'rescore';o.mkdir()
    os.environ.update(O=str(o),W=tmp,WORK19=tmp,MPLCONFIGDIR=str(w/'mpl'),XDG_CACHE_HOME=str(w/'xdg'))
    for glob in ('*.py','*.sh','*.md','*.png','inventory.csv','seals.csv','static.csv'):
        for f in s.glob(glob):shutil.copy(f,o)
    def run(*cmd):sp.run(cmd,cwd=o,check=True)
    def py(f):run(sys.executable,f+'.py')
    for name in ['build.sh','historical.sh']:run('bash',name)
    if native:py('native')
    else:
        for p in [s/'native.csv',s/'posthoc_direct.csv',s/'posthoc_signs.csv']:shutil.copy(p,o)
    run(sys.executable,'-c',"""import paired,rawextras,direct,os
from pathlib import Path
data={p.stem:p.read_bytes() for p in (Path(os.environ['N'])/'data/runs').glob('*.npz')}
db=paired.hydrate(data); paired.common(db);direct.verify(db);rawextras.extras(data,db)""")
    run('bash','runold.sh')
    for name in ['compare','corrections']+(['posthoc']if native else [])+['ordering','attest','check']:py(name)
    import csv
    def rows(p):
        with p.open(newline='') as f:return sorted(csv.reader(f))
    delta=[p.name for p in s.glob('*.csv')if rows(p)!=rows(o/p.name)]
    print('Changed CSV files',delta)
    assert not delta
PY
