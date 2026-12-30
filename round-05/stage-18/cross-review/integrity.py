from inputs18 import *
def git(*args):return subprocess.check_output(['git','-C',str(repo),*args])
def sha(b):return hashlib.sha256(b).hexdigest()
def listing(data):
    rows=[l.split(maxsplit=1)for l in data.decode().splitlines()]
    assert len({r[1]for r in rows})==len(rows)
    return {key:h for h,key in rows}
def validate(path,root,allfiles):
    items=listing(path.read_bytes())
    for name,h in items.items():
        p=root/name;assert p.resolve().is_relative_to(path.parent)and sha(p.read_bytes())==h
    if allfiles:
        assert {str(p.relative_to(root))for p in path.parent.rglob('*') if p.is_file()and p!=path}==set(items)
    return len(items)
T0=os.environ['T'];tip=os.environ['N0']
old=T0;seals=[]
for stage in ('A_prereg','A_final','B_prereg','final'):
    name='round-05/stage-18/neon/seal_'+stage+'.txt'
    tags=git('rev-list','--reverse',tip,'--',name).decode().strip().splitlines()
    for idx,v in enumerate(tags):
        git('merge-base','--is-ancestor',old,v)
        body=git('show',v+':'+name)
        if idx+1==len(tags):assert body==(S18/name).read_bytes()
        for path,h in listing(body).items():
            assert path.startswith('round-05/stage-18/neon/')and '..'not in Path(path).parts
            snapshot=git('rev-parse',v+':'+path).decode().strip()
            if v==tip or snapshot==git('rev-parse',tip+':'+path).decode().strip():data=(S18/path).read_bytes()
            else:
                assert idx==0 and stage=='A_prereg'and path.endswith('/src/run_s18_a.py')
                data=git('show',v+':'+path)
                (Q/'runner.diff').write_bytes(git('diff',v,tip,'--',path))
            assert sha(data)==h
        seals.append(dict(stage=stage,commit=v,files=len(listing(body)),sha256=sha(body)))
        old=v
    assert validate(S18/name,S18,stage=='final')==seals[-1]['files']
assert old==tip
for d in [C18,SH]:print(d.name,validate(d/'MANIFEST.sha256',d,True))
for name in ['raw.sha256','registration.sha256']:print(name,validate(C18/name,C18,False))
print(write('seals',seals).to_string(index=False))
assert len(plan)==plan.id.nunique()==264 and (plan.groupby('offset').n.nunique()==2).all()
assert {k:int(v) for k,v in plan.groupby('phase').size().items()}=={'A':40,'B':224}
assert plan.steps.sum()==591360000
assert len(list((C18/'data').glob('*.npz')))==66 and len(list((N18/'data/states').glob('*.npz')))==264
nlogs=pd.concat([read(N18/'data'/p)for p in ('a2_runlog_40paths.csv','b_runlog_wave_96k.csv','b_runlog_wave_128k.csv')])
assert len(nlogs)==nlogs.job_id.nunique()==264 and set(nlogs.job_id)==set(plan.id) and sum(nlogs.total_steps)==plan.steps.sum()
no=read(N18/'data/b_common_checks_264paths.csv').set_index('job_id')
assert not no.total_guards.any() and not no.n_common_violations.any() and len(no)==264
for p in SH.glob('*.csv'):assert p.read_bytes()==(C18/'inputs'/p.name).read_bytes()
assert (SH/'states.bin').read_bytes()==(C18/'inputs/states.bin').read_bytes()
assert len(starts)==132 and len(pairs)==64
l=[]
for side in 'CN':
    for r in plan.itertuples():
        x,d=raw(side,r); assert no.loc[r.id,'reused_from_phase_A']==(r.phase=='A')
        exact=''
        if r.direction=='base':
            a,b=oldbase(side,r.seed,r.source,r.n)
            exact=equal(a[:21],x)and equal(b[:20],d)
            if side=='N':
                with load(N18/f'data/states/{r.id}.npz')as z,load(PRI/f'neon/data/b1_states/{r.seed}_1720_{r.source}_base_{r.n}.npz')as oldb:
                    exact=exact and all(equal(z[k],oldb[k][:20]) for k in ['seg_steps','seg_guards','seg_reasons'])
            else:
                with load(C18/f'data/base_{r.n}.npz')as z,load(PRI/f'codex/data/{r.seed}_1720_{r.source}_base_{r.n}.npz')as oldb:
                    exact=exact and equal(z['stats'][:,r.center],oldb['stats'][:20])
            assert exact
        if r.direction=='direct' and side=='C':
            with load(PRI/f'codex/diag/base{r.center}_{r.n}.npz')as z:
                ix=(r.power==7)*2+(r.sign==1)
                exact=equal(z['edges'][:,ix],x)and equal(z['dense'][:,:,ix],d)
                assert exact
        l.append(dict(team=side,id=r.id,phase=r.phase,initial=sha(x[0].tobytes()),whole_state=sha(x[0].tobytes()+d.tobytes()),steps=r.steps,through=1740,old_exact=exact))
u=write('audit_paths',l)
assert (u.groupby('id').initial.nunique()==1).all()
print(u.groupby(['team','phase']).steps.agg(['size','sum']))
