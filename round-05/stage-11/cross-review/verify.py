"""Verify local copies. Run from cross-review. Optional original ZIP and git repository arguments."""
from pathlib import Path
import hashlib,sys,zipfile,subprocess
from datetime import datetime,timezone,timedelta
import platform
import scipy,numpy,pandas,matplotlib
from collections import Counter
def sha(s):return hashlib.sha256(s).hexdigest()
def manifest(root,f):
    files=set()
    for row in f.read_text().splitlines():
        digest,path=row.split(None,1)
        x=(root/path.strip().lstrip('*')).resolve()
        assert x.is_relative_to(root.resolve()) and x not in files
        assert x.is_file() and sha(x.read_bytes())==digest,x
        files.add(x)
    print(f.name,len(files),'verified')
    return files
N=Path('../neon').resolve()
C=Path('../codex').resolve()
R=Path('../../../').resolve()
seal=N/'seal_final.txt'
assert sha(seal.read_bytes())=='141414f84975f4098936ac5bf56957e21be061f7e7e6a7b5e79d12f49991b45e'
sets=[manifest(R,f) for f in sorted(N.glob('seal_*.txt'))]
assert len(sets)==4 and sets[0]=={f for f in N.rglob('*') if f.is_file() and f!=seal}
assert sha((C/'MANIFEST.sha256').read_bytes())=='d0368b8e184006a4a0fecc7509a03f9507580143af6f0537a5bd1451fd94d7a6'
for f in sorted(C.glob('*.sha256')):manifest(C,f)
for f in (C/'inputs').iterdir():assert f.read_bytes()==(Path('inputs')/f.name).read_bytes()
for f in (C/'src').iterdir():
    if f.is_file() and f.suffix!='.so':assert f.read_bytes()==(Path('src')/f.name).read_bytes()
if len(sys.argv)>1:
    z=Path(sys.argv[1])
    assert sha(z.read_bytes())=='834721a84b8314d4310af4429f6c259e9474f44f60d7dc78d9df8b0469a087ef'
    with zipfile.ZipFile(z) as a:
        assert a.comment.decode().strip()=='79063c799a0c3794fd61b2c20775b8ba23a2f586'
        assert a.testzip() is None
        for f in C.rglob('*'):
            if f.is_file():assert a.read(str(f.relative_to(R)))==f.read_bytes()
        print('Original Codex ZIP, paths and comment verified')
if len(sys.argv)>2:
    def git(*args):return subprocess.check_output(['git','-C',sys.argv[2],*args])
    new='e6308231883511c30101fac75796445f51f93677'
    old='54ca93fda7c16884a1bdd1bfa89043f7c570de34'
    git('merge-base','--is-ancestor',old,new)
    for f in N.rglob('*'):
        if f.is_file():assert git('show',new+':'+str(f.relative_to(R)))==f.read_bytes()
    print('All Neon files match pinned Git objects')
    for entry in Path('reference').iterdir():
        s=entry.name
        if s.startswith('TASK'):src=s
        else:
            prefix='round-05/stage-10/'
            if s=='stage10.csv':src=prefix+'cross-review/audit.csv'
            elif s=='ramp25_64000.npz':src=prefix+'codex/part2/'+s
            elif s in ['ramp25_96000.npz','ramp25_128000.npz']:src=prefix+'codex/sensitivity/'+s
            else:src=prefix+'cross-review/supplements/'+s
        assert entry.read_bytes()==git('show',old+':'+src)
    print('Stage 10 reference paths, task sheets and base ancestry verified')
    print(git('log','--format=%H %aI',old+'..'+new,'--','round-05/stage-11/neon').decode())
print('Checks',datetime.now(timezone(timedelta(hours=8))).isoformat())
print(platform.platform(),platform.python_version(),subprocess.check_output(['gcc','-dumpfullversion']).decode().strip())
for m in [scipy,numpy,pandas,matplotlib]:print(m.__name__,m.__version__)
