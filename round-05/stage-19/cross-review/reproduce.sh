#!/bin/bash
set -euo pipefail
umask 077
cd "$(dirname "$0")"
export TZ=Australia/Perth PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 verify.py
case "${1:---verify}" in
   --verify) exit 0;;
   --tables|--full) ;;
   *) echo 'Use --verify, --tables or --full';exit 2;;
esac
export R=${R:-/workspace/project-r05} W=${W:-/workspace/stage19-codex} S=${S:-/workspace/Codex-R05-Stage19-sealed.zip}
export CACHE12=${CACHE12:-/workspace/r12-tmp/cells} CACHE15=${CACHE15:-/workspace/r15-tmp/cells}
export N0=fde00b61340e814775a8211fbb3f2fc35dc308c9 C0=321d0b252995db8b26b35979806275cd02d86643 T0=2340379322abb6c3474142f981a64a434d635e20 U0=03c5ec7dd45c99016064a73cfc2daa178d007b94 H0=c3e0205af59709dd0021917cb48b2da8f6f186a7
export F=$R/round-05 V=$R/round-05/stage-18 B=$W/round-05/stage-19/codex
export PYTHONPATH="$B"
python3 - "$1" <<'PY'
import os,sys,tempfile,shutil,subprocess as sp
from pathlib import Path
base=Path.cwd()
with tempfile.TemporaryDirectory(prefix='audit-r5-s19-')as tmp:
    d=Path(tmp);out=d/'review';work=d/'work';snap=d/'snapshot'
    for p in [out,work,snap]:p.mkdir()
    for path in [*base.glob('*.py'),*base.glob('*.sh')]:shutil.copyfile(path,out/path.name)
    os.environ.update(D=str(d),WORK19=str(work),N=str(snap/'round-05/stage-19/neon'),MPLCONFIGDIR=str(work/'mpl'),XDG_CACHE_HOME=str(work))
    os.chdir(out)
    with sp.Popen(['git','-C',os.environ['R'],'archive',os.environ['N0'],'round-05/stage-19/neon'],stdout=sp.PIPE)as p:
        sp.run(['tar','-x','-C',str(snap)],stdin=p.stdout,check=True)
        assert p.wait()==0
    for f in ['audit.sh','native.sh','lineage.py','field.py','archive.py','compare.py','verify_tables.py','consensus.py']+(['replay.py','self_replay.py','extra_guard.py']if sys.argv[1]=='--full' else []):
        sp.run(['bash' if f.endswith('.sh')else sys.executable,f],check=True)
    tables=sorted(out.glob('*.csv'))
    assert len(tables)==(28 if sys.argv[1]=='--full'else 25)
    differences=[p.name for p in tables if p.read_bytes()!=(base/p.name).read_bytes()]
    print('Recomputed tables',len(tables),'byte differences',differences)
    if differences:raise SystemExit('Check floating point environment before interpreting the differences')
PY
