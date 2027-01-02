import hashlib,os,csv,subprocess as sp,zipfile,io
from pathlib import Path
from collections import Counter
D,N,C,W,NR,Z,P,R,S=[Path(os.environ[k])for k in 'D N C W NR Z P R S'.split()]
N0,C0,T0,H,I=[os.environ[k]for k in 'N0 C0 T0 H0 I0'.split()]
nbase='round-05/stage-22/neon/'
cbase='round-05/stage-22/codex/'
def git(p,*a):return sp.check_output(['git','-C',str(p),'--no-lazy-fetch',*a])
def ls(p,t,b):
    db={}
    for r in git(p,'ls-tree','-r',t,'--',b).decode().splitlines():
        tags,f=r.split('\t');mode,ty,h=tags.split()
        assert ty=='blob'and mode in ('100644','100755')and f.startswith(b)and '..' not in f
        db[f]=h
    return db
def sha(b):return hashlib.sha256(b).hexdigest()
def assert_blob(b,h):assert hashlib.sha1(b'blob %d\0'%len(b)+b).hexdigest()==h
def put(f,rows):
    with open(f+'.csv','w')as o:
        a=csv.DictWriter(o,fieldnames=rows[0].keys());a.writeheader();a.writerows(rows)
def manifests(f):
    m={}
    for line in f.read_text().splitlines():
        h,p=line.split('  ',1)
        assert len(h)==64 and '..'not in p and not p.startswith('/') and p not in m
        m[p]=h
    return m
def prep():
    assert git(P,'rev-parse','HEAD').decode().strip()==T0
    assert git(Z,'rev-parse','HEAD').decode().strip()==C0
    assert git(NR,'merge-base',N0,T0).decode().strip()==T0
    assert not git(NR,'diff','--name-only',H,N0,'--','round-05/stage-21')
    assert not git(NR,'diff','--name-only',I,N0,'--','round-05/stage-22/shared')
    assert not git(NR,'diff','--name-only',T0,N0,'--','TASK-05-22.md','TASK-05-22.en.md','round-05/stage-12/shared','round-05/stage-15/shared','round-05/stage-18/shared')
    commits=git(NR,'rev-list','--reverse',T0+'..'+N0,'--',nbase).decode().splitlines()
    assert len(commits)==4
    nb=ls(NR,N0,nbase);cb=ls(Z,C0,cbase)
    assert nb[nbase+'seal_final.txt']=='8c05f7dae69f7895bcf6379e5cdd9556c33b929a'
    inventory=[];seals=[]
    for fn,h in nb.items():
        if fn.startswith(nbase+'data/runs/'):continue
        b=git(W/'meta.git','cat-file','blob',h);assert_blob(b,h)
        dest=D/'snapshot'/fn;dest.parent.mkdir(exist_ok=True,parents=True)
        if not dest.exists():dest.write_bytes(b);dest.chmod(0o400)
        assert dest.read_bytes()==b
        inventory.append(dict(team='N',path=fn,size=len(b),blob=h,sha=sha(b)))
    for tag,r in zip(['seal_A_prereg.txt','seal_A_final.txt','seal_B_prereg.txt','seal_final.txt'],commits):
        a=ls(NR,r,nbase);m=manifests(N/tag)
        assert a[nbase+tag]==nb[nbase+tag]
        missing=[];moved=[]
        for f,h in m.items():
            if f not in a or f not in nb:missing.append(f);continue
            if a[f]!=nb[f]:moved.append(f);continue
            if f.startswith(nbase+'data/runs/'):continue
            assert sha((D/'snapshot'/f).read_bytes())==h,f
        assert tag!='seal_final.txt'or set(m)==set(nb)-{nbase+tag}
        seals.append(dict(team='N',rev=r,file=tag,listed=len(m),missing=' '.join(missing),changed=' '.join(moved),runs=sum('/data/runs/'in e for e in m)))
    assert sha(S.read_bytes())=='7dc4ca27e55adafdd8e32a06ea6913efd455e0c625b62249f13cdc0368f71cda'
    m=manifests(C/'seal_final.txt');assert set(m)==set(cb)-{cbase+'seal_final.txt'}
    with zipfile.ZipFile(S)as z:
        assert z.comment.decode()==C0 and {k for k in z.namelist()if not k.endswith('/')}==set(cb)
        for f,h in cb.items():
            b=z.read(f);assert b==(Z/f).read_bytes();assert_blob(b,h)
            if f in m:assert sha(b)==m[f]
            inventory.append(dict(team='C',path=f,size=len(b),blob=h,sha=sha(b)))
    seals.append(dict(team='C',rev=C0,file='seal_final.txt',listed=len(m),missing='',changed='',runs=72))
    put('seals',seals);put('static',inventory)
    print('Seals',[(s['file'],s['listed'],s['missing'],s['changed'],s['runs'])for s in seals])
    print('Files',len(nb),len(cb),'Static bytes',sum(r['size'] for r in inventory if r['team']=='N'))
if __name__=='__main__':prep()
