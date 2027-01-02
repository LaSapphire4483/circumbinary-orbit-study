#!/usr/bin/env bash
set -euo pipefail
umask 077
export TZ=Australia/Perth PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd "$(dirname "$0")"
python3 verify.py
case "${1:---verify}" in
  --verify) exit 0 ;;
  --tables|--full) ;;
  *) echo 'Use --verify, --tables or --full' >&2; exit 2 ;;
esac
: "${R:?repository}" "${CACHE12:?original cells}" "${CACHE15:?extended cells}"
export P=${P:-"$R/round-05/stage-21/codex"} E=${E:-"$R/round-05/stage-22/shared"} B="$R/round-05/stage-19/codex"
export PYTHONPATH="$B" R CACHE12 CACHE15
base=$PWD
(cd "$E"; sha256sum --quiet -c "$base/records/shared.sha256";python3 prepare.py)
(cd "$P"; bash rerun.sh --verify)
(cd "$B"; bash audit.sh)
python3 - "$1" <<'PY'
from pathlib import Path
import subprocess as sp,sys,os,tempfile,shutil,csv
d=Path.cwd()
with tempfile.TemporaryDirectory(prefix='r22-')as root:
    w=Path(root);e=w/'calc';e.mkdir()
    os.environ.update(WORK19=root,MPLCONFIGDIR=str(w/'mpl'),XDG_CACHE_HOME=str(w/'cache'))
    for m in ('*.sh','*.py','registration.md','forecast.csv','*.sha256'):
        for f in d.glob(m):shutil.copyfile(f,e/f.name)
    (e/'records').symlink_to(d/'records')
    def run(*args,cwd=e):sp.run(args,cwd=cwd,check=True)
    run('bash','build.sh')
    run(sys.executable,os.environ['B']+'/engine.py',cwd=w)
    run(sys.executable,'run.py','pilot')
    if sys.argv[1]=='--full':
        (e/'raw').mkdir()
        run(sys.executable,'run.py','produce')
        def hashes(path):
            return {r['run']:r['samples']for r in csv.DictReader((path/'runs.csv').open())}
        assert hashes(e)==hashes(d)
    else:
        for path in ['runs.csv','raw']:(e/path).symlink_to(d/path)
    run('bash','check22.sh')
    run(sys.executable,'audit.py')
    diff=[p.name for p in d.glob('*.csv')if p.name not in ['runs.csv']and p.read_bytes()!=(e/p.name).read_bytes()]
    print('Changed tables',diff)
    assert not diff
PY
