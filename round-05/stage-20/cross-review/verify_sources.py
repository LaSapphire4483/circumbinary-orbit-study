"""Check both private and public provenance, with on-demand reads for large arrays."""
import subprocess as sp,os,zipfile,hashlib,csv
from pathlib import Path
R,Q,P,S,N=[Path(os.environ[k])for k in ('R','Q','P','S','N')]
c,n,t,h,u=[os.environ[k]for k in ('C0','N0','T0','H0','U0')]
prefix='round-05/stage-20/neon/'
def sha(b):return hashlib.sha256(b).hexdigest()
def git(r,*args):return sp.check_output(['git','-C',str(r),*args])
def read(k,rev=n):return git(R,'show',rev+':'+k)
def local(k):return git(Q,'show',c+':'+k)
def files(rev):return git(R,'ls-tree','-r','--name-only',rev,'--',prefix).decode().splitlines()
def source(k):
    assert k.startswith(prefix) and '..'not in k and not Path(k).is_absolute()
    return N/k[len(prefix):]
def table(name,rows):
    with open(name,'w') as f:
        w=csv.DictWriter(f,rows[0]);w.writeheader();w.writerows(rows)
for a,b in [(u,h),(h,t),(t,n)]:git(R,'merge-base','--is-ancestor',a,b)
git(R,'diff','--quiet',t,n,'--','round-05/stage-18','round-05/stage-19','TASK-05-20.md','TASK-05-20.en.md','round-05/stage-12/shared','round-05/stage-15/shared')
git(R,'diff','--quiet',t,'--','round-05/stage-18','round-05/stage-19','TASK-05-20.md','TASK-05-20.en.md','round-05/stage-12/shared','round-05/stage-15/shared')
assert sha(S.read_bytes())=='788911c642dc868d4bbca24a31756bbaee9a9b1e4a32862b07a9751a0ceea03d'
rows=[]
with zipfile.ZipFile(S)as z:
    assert z.comment.decode()==c
    for f in z.namelist():
        if f.endswith('/'):continue
        b=z.read(f);assert b==local(f)==(Q/f).read_bytes()
        rows.append(dict(team='C',path=f,size=len(b),sha=sha(b)))
    assert len(rows)==87
print('ZIP, private git and Codex files correspond',len(rows),flush=True)
neonfiles=files(n)
main=prefix+'seal_final.txt'
seals=[];allrows={}
for path in neonfiles:
    p=source(path);b=read(path);hashed=sha(b)
    rows.append(dict(team='N',path=path,size=len(b),sha=hashed))
    allrows[path]=hashed
    if p.suffix!='.npz':
        p.parent.mkdir(parents=True,exist_ok=True)
        if p.exists():assert b==p.read_bytes()
        else:p.write_bytes(b)
    if p.name.startswith('seal_'):seals.append(path)
for path in seals:
    entries={k:a for a,k in (x.split()for x in read(path).decode().splitlines()if x.strip())}
    if path==main:assert set(entries)==set(neonfiles)-{path}
    fail=[k for k,a in entries.items()if allrows.get(k)!=a]
    print(path,len(entries),'differs from final',fail)
    if path==main:assert not fail
print('Neon final',n,len(neonfiles),allrows[main]);table('inventory.csv',rows)
stages=[]
for rev in git(R,'rev-list','--reverse',t+'..'+n,'--',prefix).decode().splitlines():
    paths=files(rev);change=git(R,'diff','--name-only',rev+'^',rev,'--',prefix).decode().splitlines()
    for path in sorted(set(paths)&set(seals)):
        seal=read(path,rev)
        if path not in change:continue
        diff=[];fail=[];count=0
        for line in seal.decode().splitlines():
            if not line:continue
            a,k=line.split();source(k);count+=1
            if a!=allrows.get(k):diff.append(k[len(prefix):])
            if k not in paths or sha(read(k,rev))!=a:fail.append(k[len(prefix):])
        stages.append(dict(rev=rev,when=git(R,'show','-s','--format=%cI',rev).decode().strip(),file=path[len(prefix):],count=count,sha=sha(seal),different_final=' '.join(diff),invalid=' '.join(fail)))
    print(rev[:9],len(change),'files',','.join(k[len(prefix):] for k in change if 'src/'in k or 'preregistration'in k))
table('seal_history.csv',stages)
print('Changed seals',len(stages))
