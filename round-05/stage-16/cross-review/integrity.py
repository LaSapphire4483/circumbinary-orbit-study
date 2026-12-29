"""Stage 16 independent post-seal integrity audit."""
from pathlib import Path
import os,hashlib,subprocess,json,csv
def get(s):return Path(os.environ[s])
R,S,Q,N,C,L,F=map(get,'R S Q N C L F'.split())
NE=os.environ['NE']
def hash0(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def git(*args):return subprocess.check_output(['git','-C',R,*args])
rows=[]
def check(path,root,cover=False):
    found=set()
    for line in path.read_text().splitlines():
        if not line.strip() or line.startswith('#'):continue
        digest,f=line.split(maxsplit=1);f=f.lstrip('*')
        p=(root/f).resolve()
        assert p.is_relative_to(path.parent.resolve()) and p.is_file(),(path,f)
        assert p not in found and p!=path and hash0(p)==digest,(path,p)
        found.add(p)
    allfiles=set(i for i in path.parent.rglob('*') if i.is_file())-{path}
    if cover:assert allfiles==found,sorted([str(i.relative_to(path.parent)) for i in allfiles^found])[:10]
    print(path.relative_to(S),len(found),len(allfiles),hash0(path))
    return found
for d in (C,F/'stage-16/shared',F/'stage-15/codex',F/'stage-15/cross-review',F/'stage-14/codex',F/'stage-15/shared',F/'stage-12/shared'):
    check(d/'MANIFEST.sha256',d,True)
for s in sorted(N.glob('seal*.txt')):
    rel=str(s.relative_to(S))
    k=git('rev-list','-1',NE,'--',rel).decode().strip()
    assert git('show',k+':'+rel)==s.read_bytes()
    print('fixed',s.name,k)
    files=check(s,S,s.name=='seal_final.txt')
    if s.name!='seal_final.txt':
        for p in files:assert git('show',k+':'+str(p.relative_to(S)))==p.read_bytes(),p
for rel,ver in [('round-05/stage-16/shared','V'),('round-05/stage-15','U'),('TASK-05-16.md','T'),('round-05/stage-12/shared','E')]:
    assert git('rev-parse',NE+':'+rel)==git('rev-parse',os.environ[ver]+':'+rel),rel
    print('pinned unchanged',rel)
for k in ['states.bin','handoff.csv']:
    assert (C/'inputs'/k).read_bytes()==(F/'stage-16/shared'/k).read_bytes()
assert hash0(F/'stage-16/shared/states.bin')=='ac14051cbe3fda276e565ea73d90d8c40ac5aee27b6c01542023f6784c3e3324'
print('input digests passed')
