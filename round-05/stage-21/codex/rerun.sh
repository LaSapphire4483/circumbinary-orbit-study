#!/usr/bin/env bash
set -euo pipefail
umask 077
export TZ=Australia/Perth PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cd "$(dirname "$0")"
python3 verify.py
case "${1:---verify}" in
 --verify) exit 0 ;;
 --tables|--full) ;;
 *) echo 'Choose --verify, --tables or --full' >&2; exit 2 ;;
esac
: "${R:?pinned public repository}" "${CACHE15:?expanded second ephemeris}" "${CACHE12:?expanded first ephemeris}"
export CACHE12 CACHE15 R
export B="$R/round-05/stage-19/codex"
(cd "$R/round-05/stage-21/shared"; sha256sum --quiet -c MANIFEST.sha256;python3 build_inputs.py)
(cd "$B";sha256sum --quiet -c MANIFEST.sha256;bash audit.sh)
bash "$R/round-05/stage-20/replay-review.sh" --verify
cmp records/TASK-05-21.md "$R/TASK-05-21.md"
cmp records/TASK-05-21.en.md "$R/TASK-05-21.en.md"
python3 - "$1" <<'PY'
from pathlib import Path
import os,sys,shutil,subprocess as sp,tempfile,csv
base=Path.cwd()
with tempfile.TemporaryDirectory(prefix='r05s21-')as tmp:
    w=Path(tmp);o=w/'repeat';o.mkdir()
    for mask in ('*.py','*.sh','tests/*.py','supplement/*.py'):
        for f in base.glob(mask):
            d=o/f.relative_to(base);d.parent.mkdir(exist_ok=True);shutil.copyfile(f,d)
    os.environ.update(WORK19=str(w),PYTHONPATH=str(o)+os.pathsep+os.environ['B'],MPLCONFIGDIR=str(w/'mpl'),XDG_CACHE_HOME=str(w/'cache'))
    def run(*args,cwd=o):sp.run(args,cwd=cwd,check=True)
    run('bash','build.sh')
    run(sys.executable,os.environ['B']+'/engine.py',cwd=w)
    run(sys.executable,'run.py','pilot')
    if sys.argv[1]=='--full':
        (o/'raw').mkdir()
        run(sys.executable,'tests/limits.py')
        run(sys.executable,'run.py','produce')
        def index(p):
            return {a['run']:{k:v for k,v in a.items()if k!='seconds'} for a in csv.DictReader((p/'runs.csv').open())}
        assert index(o)==index(base)
    else:
        (o/'runs.csv').symlink_to(base/'runs.csv');(o/'raw').symlink_to(base/'raw')
    run('bash','scores.sh')
    tables=[p.relative_to(base)for p in base.glob('*.csv')if p.name!='runs.csv']+[Path('supplement/weights.csv')]+[p.relative_to(base)for p in (base/'tests').glob('*.csv')if p.name not in ('kepler.csv','ramp.csv','jacobian.csv')]
    diff=[str(p)for p in tables if (o/p).read_bytes()!=(base/p).read_bytes()]
    print('Byte-tested tables',len(tables),'differences',diff)
    assert not diff
PY
