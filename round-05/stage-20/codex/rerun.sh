#!/bin/bash
set -euo pipefail
umask 077
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 TZ=Australia/Perth
python3 verify.py
case "${1:---verify}" in
    --verify) exit 0;;
    --tables|--full) ;;
    *) echo 'Choose --verify, --tables or --full' >&2;exit 2;;
esac
: "${R:?absolute repository path}" "${CACHE12:?original cache}" "${CACHE15:?extended cache}"
export R CACHE12 CACHE15
export B="$R/round-05/stage-19/codex"
export PYTHONPATH="$PWD:$B"
(cd "$B";sha256sum --quiet -c MANIFEST.sha256)
python3 - "$1" <<'PY'
import os,sys,shutil,tempfile,subprocess as sp
from pathlib import Path
base=Path.cwd()
with tempfile.TemporaryDirectory(prefix='st20-')as tmp:
    root=Path(tmp);work=root/'work';out=root/'out'
    for p in [work,out,out/'records',out/'supplement']:p.mkdir()
    os.environ.update(WORK19=str(work),PYTHONPATH=str(out)+os.pathsep+os.environ['B'],MPLCONFIGDIR=str(work/'mpl'),XDG_CACHE_HOME=str(work))
    for mask in ('*.sh','*.py','*.cpp','registration.*','records/pinned.txt','records/TASK*.md','supplement/*.py'):
        for p in base.glob(mask):shutil.copyfile(p,out/p.relative_to(base))
    for p in ('raw','raw.sha256'):(out/p).symlink_to(base/p)
    os.chdir(out)
    def run(args,**kw):sp.run(args,check=True,**kw)
    run(['bash','build.sh']);run(['bash','scores.sh'])
    for f in ['rates','limit']+(['refine'] if sys.argv[1]=='--full'else []):run([sys.executable,'supplement/'+f+'.py'])
    tables=sorted([*out.glob('*.csv'),*out.glob('supplement/*.csv')])
    assert len(tables)==(16 if sys.argv[1]=='--full'else 15)
    bad=[str(p.relative_to(out))for p in tables if p.read_bytes()!=(base/p.relative_to(out)).read_bytes()]
    print('Tables',len(tables),'differences',bad)
    if bad:raise ValueError('Check runtime, numerical environment and affected quantities')
    if sys.argv[1]=='--full':
        import numpy as np
        for f in (out/'supplement').glob('*.npz'):
            with np.load(f)as a,np.load(base/'supplement'/f.name)as b:assert a['values'].tobytes()==b['values'].tobytes()
        again=root/'again';again.mkdir()
        for d in ('records','raw'):(again/d).mkdir()
        for f in out.glob('*.py'):shutil.copyfile(f,again/f.name)
        os.chdir(again);os.environ['PYTHONPATH']=str(again)+os.pathsep+os.environ['B']
        with open('records/input.log','w')as fp:run(['bash','audit.sh'],cwd=os.environ['B'],stdout=fp)
        with open('records/baseline.log','w')as fp:run([sys.executable,os.environ['B']+'/engine.py'],cwd=work,stdout=fp)
        with open('records/pilot20.log','w')as fp:run([sys.executable,'solver.py'],stdout=fp)
        run([sys.executable,'integrate20.py'])
        for f in (base/'raw').glob('*.npz'):
            with np.load(f)as a,np.load(again/'raw'/f.name)as b:
                assert set(a.files)==set(b.files)
                for k in a.files:
                    x,y=a[k],b[k]
                    if k=='stats':x,y=x[:,:-1],y[:,:-1]
                    assert x.shape==y.shape and x.dtype==y.dtype and x.tobytes()==y.tobytes(),(f.name,k)
        print('All trajectory arrays and source integrations reproduced')
PY
