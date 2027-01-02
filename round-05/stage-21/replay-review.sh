#!/usr/bin/env bash
set -euo pipefail
umask 077
export TZ=Australia/Perth PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
here=$(cd "$(dirname "$0")" && pwd)
export R=$(cd "$here/../.." && pwd)
export F=$R/round-05 B=$R/round-05/stage-19/codex T=$R/round-05/stage-20 U=$R/round-05/stage-19 V=$R/round-05/stage-18
export P="$here/codex" N=$(cd "$here/neon" && pwd -P) O="$here/cross-review" J="$here/shared"
cd "$R"
sha256sum --quiet -c "$P/seal_final.txt"
sha256sum --quiet -c "$N/seal_final.txt"
(cd "$J";sha256sum --quiet -c MANIFEST.sha256; python3 build_inputs.py)
(cd "$P";bash rerun.sh --verify; cmp records/TASK-05-21.md "$R/TASK-05-21.md"; cmp records/TASK-05-21.en.md "$R/TASK-05-21.en.md")
(cd "$O";sha256sum --quiet -c MANIFEST.sha256; python3 check.py)
python3 - <<'PY'
from pathlib import Path
import csv,hashlib,os
s=Path(os.environ['O'])
entries=list(csv.DictReader((s/'inventory.csv').open()))
for e in entries:
    p=Path(e['path'])
    assert p.is_file() and hashlib.sha256(p.read_bytes()).hexdigest()==e['sha256'],p
for e in csv.DictReader((s/'seals.csv').open()):
    missing=e['absent'].split()
    assert all(x.endswith('.pyc') for x in missing)
    count=0
    for line in Path(e['seal']).read_text().splitlines():
        h,f=line.split('  ',1)
        if f in missing:continue
        assert hashlib.sha256(Path(f).read_bytes()).hexdigest()==h,f
        count+=1
    assert count==int(e['verified'])
print('Stage 21 inventory matches',len(entries))
PY
case "${1:---verify}" in
  --verify) exit 0 ;;
  --tables|--native) ;;
  *) echo 'Choose --verify, --tables or --native' >&2; exit 2 ;;
esac
: "${CACHE12:?first cache}" "${CACHE15:?second cache}"
export PYTHONPATH="$B" CACHE12 CACHE15
(cd "$B"; bash audit.sh)
python3 - "$1" <<'PY'
from pathlib import Path
import tempfile,os,shutil,subprocess,sys
s=Path(os.environ['O'])
with tempfile.TemporaryDirectory(prefix='r05s21-') as tmp:
    d=Path(tmp)
    os.environ.update(O=tmp,W=tmp,WORK19=tmp,XDG_CACHE_HOME=str(d/'cache'),MPLCONFIGDIR=str(d/'mpl'))
    for p in list(s.glob('*.py'))+[s/'compile.sh']:
        shutil.copyfile(p,d/p.name)
    def run(*cmd):subprocess.run(cmd,cwd=d,check=True)
    run('bash','compile.sh')
    run(sys.executable,os.environ['B']+'/engine.py')
    for k in ['probes','raw','compare','derived','validate','partA','weights','plot']:run(sys.executable,k+'.py')
    if sys.argv[1]=='--native':
        for k in ['native','supplement']:run(sys.executable,k+'.py')
    else:
        for name in ['posthoc_native.csv','posthoc_guard_control.csv']:shutil.copyfile(s/name,d/name)
    run(sys.executable,'corrections.py')
    for p in [*s.glob('*.md'),s/'corrections.log']:shutil.copyfile(p,d/p.name)
    for name in ['inventory.csv','seals.csv']:shutil.copyfile(s/name,d/name)
    run(sys.executable,'check.py')
    assert not [p.name for p in s.glob('*.csv') if (d/p.name).read_bytes()!=p.read_bytes()]
    print('All review tables match')
PY
