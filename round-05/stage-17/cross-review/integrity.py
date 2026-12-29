from common import *
import subprocess
def git(*a):return subprocess.check_output(['git','-C',os.environ['R'],*a])
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def verify(man,root,cover=False,version=None):
    files=set()
    for s in man.read_text().splitlines():
        h,name=s.split(maxsplit=1);p=root/name
        assert p.resolve().is_relative_to(man.parent)and p not in files 
        if version:
            old=git("show",version+":"+name);assert hashlib.sha256(old).hexdigest()==h
            if sha(p)!=h:
                assert name=="round-05/stage-17/neon/src/run_s17_a.py" and man.name=="seal_A_prereg.txt"
                print("declared runner revision",name,h,sha(p))
                (Q/"A_runner.diff").write_bytes(git("diff",version,os.environ["NE"],"--",name))
        else:assert sha(p)==h,p
        files.add(p)
    if cover:assert files=={x for x in man.parent.rglob('*') if x.is_file()and x!=man},man
    print(str(man.relative_to(S17)),len(files),sha(man));return files
for d in [SH,C17,B16/'codex',B16/'follow-up',B16/'cross-review',B16/'shared',EP12,EP15]:
    verify(d/'MANIFEST.sha256',d,True)
ne=os.environ['NE'];prev0=os.environ['T']
for m in ['seal_A_prereg.txt','seal_A_final.txt','seal_B_prereg.txt','seal_final.txt']:
    p=N17/m;rel=str(p.relative_to(S17));v=git('rev-list','-1',ne,'--',rel).decode().strip()
    assert git('show',v+':'+rel)==p.read_bytes()
    assert not subprocess.call(['git','-C',os.environ['R'],'merge-base','--is-ancestor',prev0,v]);prev0=v
    print('frozen',v)
    verify(p,S17,m=='seal_final.txt',v if m!='seal_final.txt' else None)
assert prev0==ne
for path0,ver in [('round-05/stage-16/codex','U'),('round-05/stage-16/cross-review','U'),('round-05/stage-16','T'),('TASK-05-17.md','T'),('TASK-05-17.en.md','T'),('round-05/stage-17/shared','V'),('round-05/stage-12/shared','000178551c697b1a21dbeb848aca9b652df75955'),('round-05/stage-15/shared','a35549379032b595c63001aee2b26def98cdc4ad')]:
    ver=os.environ.get(ver,ver)
    assert git('rev-parse',ne+':'+path0)==git('rev-parse',ver+':'+path0)
    print('fixed',ver,path0)
assert len(plan)==144 and len({r['id']for r in plan})==144
assert len(cells)==600 and sorted(cells)==list(range(1300,1900))
old=read(SH/'starts.csv');sign=read(SH/'perturbed.csv')
for i,r in sign.iterrows():
    x=np.fromfile(SH/'starts.bin','<f8',count=4,offset=r.base_offset);y=np.fromfile(SH/'perturbed.bin','<f8',count=4,offset=r.offset)
    assert equal(y,np.array([float.fromhex(r[k]) for k in ('x','y','px','py')]))
    step=(y-x)/scale;ix=['x','y','px','py'].index(r.axis)
    assert np.count_nonzero(step)==1 and abs(step[ix]/(r.epsilon*r.sign)-1)<4e-8
    assert hashlib.sha256(y.tobytes()).hexdigest()==r.row_sha256
rows=[];ctrl=[]
for s in 'CN':
    for r in plan:
        x,y=raw(s,r);n=int(r['steps_per_segment']);i=int(r['start']);k=len(y)
        rows.append(dict(team=s,id=r['id'],group=r['study'],epoch=i,steps=n*k,guards=0,timeout=False,stop=i+k,edges=len(x),samples=k*256,source=r['source'],seed=r['seed'],n=n,input_hex=hashlib.sha256(x[0].tobytes()).hexdigest()))
        if r['native_for']==s:
            e,v=old16(s,'Y',r['seed'],n);j=i-1500
            if s=='C':
                with load(C17/f'data/{r["id"]}.npz')as a,load(B16/f'codex/data/Y_{r["seed"]}_128000.npz')as b:tests=equal(a['stats'],b['stats'][j:])
            else:
                with load(N17/f'data/b1_states/{r["id"]}.npz')as a,load(B16/f'neon/data/b_states/b16_Y_{r["seed"]}_fut128000.npz')as b:tests=all(equal(a[f],b[f][j:]) for f in ['seg_guards','seg_steps','seg_reasons'])
            ctrl.append(dict(team=s,id=r['id'],boundaries=len(x),samples=k*256,edge_bits=equal(x,e[j:]),sample_bits=equal(y,v[j:]),guard_bits=tests))
df=write('raw_inventory',rows);co=write('controls',ctrl)
assert len(co)==8 and co[['edge_bits','sample_bits','guard_bits']].all().all()
assert (df.groupby('team').steps.sum()==537600000).all() and (df.groupby('id').input_hex.nunique()==1).all()
print(df.groupby(['team','group']).steps.agg(['size','sum']));print('verified 8 originals and 64 signed starts, 8 native controls')
