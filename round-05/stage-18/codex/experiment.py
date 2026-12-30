"""Stage 18. Batch the common starts in fixed lane order. No other team's Stage 18 files."""
from orbit import *
from probes import probes
from itertools import product
prev=Path(os.environ['PREV'])
sh=Path(os.environ['SH'])
paths=pd.read_csv('inputs/plan.csv',keep_default_na=False)
conditions=pd.read_csv('inputs/centers.csv',float_precision='round_trip')
targets=pd.read_csv('inputs/pairs.csv',float_precision='round_trip')
states=np.fromfile('inputs/states.bin','<f8').reshape(-1,4)
directions=['direct','flat','flip','swap','swaprev','normal','turn0','turn']
def groups():
    m=paths.copy();m['block']=[f'{d}{j}' if d!='base' else 'base' for j,d in zip(m.center,m.direction)]
    for (phase,n,label),df in m.groupby(['phase','n','block'],sort=False):
        assert len(df)==4
        if label=='base':assert list(df.center)==[0,1,2,3]
        else:assert list(zip(df.power,df.sign))==[(8,-1),(8,1),(7,-1),(7,1)]
        yield phase,n,label,df.id.tolist(),df.offset.to_numpy()//32
jobs=list(groups())
assert len(jobs)==66 and len(paths)==264 and paths.steps.sum()==591360000
def file(n,label):return Path('data')/f'{label}_{n}.npz'
def checked():
    assert len(hashes)==600 and sorted(hashes)==list(range(1300,1900))
    assert q.shape==(601,3,4)
    for name in ['plan.csv','centers.csv','states.csv','states.bin','pairs.csv']:
        assert (Path('inputs')/name).read_bytes()==(sh/name).read_bytes()
    for name in ['driver.py','orbit.py','probes.py','kepler.py','src/lanes.c','src/map.c','src/stage.c','src/table.h']:
        assert Path(name).read_bytes()==(prev/name).read_bytes()
    assert np.isfinite(states).all() and states.shape==(132,4)
    for f in ('anchors.bin','finer.bin'):assert (P/f).read_bytes()[-192:]==(Z/f).read_bytes()[:192]
    subprocess.run(['sha256sum','--quiet','-c','MANIFEST.sha256'],cwd=sh,check=True)
    subprocess.run(['sha256sum','--quiet','-c','MANIFEST.sha256'],cwd=prev,check=True)
    subprocess.run([sys.executable,sh/'design.py'],check=True)
    for path0,root0 in [(P,cache[0]),(Z,cache[1])]:
        subprocess.run(['sha256sum','--quiet','-c',path0/'cells.sha256'],cwd=root0,check=True)
    print('All 200 + 400 blocks, both seams, per-state inputs, old kernel checked',flush=True)
    build();probes()
    so=library()
    for k in G:
        for label in ('base','direct0','flat0'):
            job=next(x for x in jobs if x[1:3]==(k,label))
            a0=states[job[-1]].copy();s=a0.copy()
            y,t=segment(so,grid(1720),k,'Y',s)
            assert not t[:,1].any()
            one,rec=segment(so,grid(1720),k,'Y',a0[:1].copy())
            assert bits(y[:,0],one[:,0]) and bits(t[0],rec[0])
            if label=='base':
                with load(prev/f'data/C128_1720_C_base_{k}.npz')as z: assert bits(y[:,0],z['dense'][0])
            if label=='direct0':
                with load(prev/f'diag/base0_{k}.npz')as z: assert bits(y,z['dense'][0])
            print('pilot',k,label,'scalar matches, no guards',flush=True)
def compute(p):
    (phase,n,label,ids,nums),deadline=p
    so=library();x=states[nums].copy();edges=[x.copy()];dense=[];stats=[];timeout=False
    for t in range(1720,1740):
        if time.monotonic()>=deadline:timeout=True;break
        obs,rec=segment(so,grid(t),n,'Y',x)
        stats.append(rec)
        if rec[:,1].any():break
        edges.append(x.copy());dense.append(obs)
    with file(n,label).open('xb')as z:
        np.savez(z,edges=edges,dense=dense,stats=stats,phase=phase,n=n,ids=ids,rows=nums,timeout=timeout,blocks=[hashes[i]for i in range(1720,1720+len(dense))])
    good=len(edges)==21
    print('finished',n,label,len(dense),timeout,flush=True)
    return good
def old_control():
    for phase,n,label,ids,nums in jobs:
        if phase!='A':continue
        with load(file(n,label))as z:
            if label=='base':
                for k in range(4):
                    v=conditions.iloc[k]
                    with load(prev/f'data/{v.seed}_1720_{v.source}_base_{n}.npz')as old:
                        assert bits(z['edges'][:,k],old['state'][:21]) and bits(z['dense'][:,:,k],old['dense'][:20]) and bits(z['stats'][:,k],old['stats'][:20])
            else:
                with load(prev/f'diag/base{label[-1]}_{n}.npz')as old:
                    for name in ['edges','dense','stats']:assert bits(z[name],old[name])
    print('All 8 baselines and 32 direct trajectories reproduce Stage 17 Codex bitwise including 256 samples and guards',flush=True)
if __name__=='__main__':
    subprocess.run(['sha256sum','--quiet','-c','registration.sha256'],check=True)
    begin=time.monotonic()
    checked()
    with mp.get_context('fork').Pool(4)as pool:
        for phase in ['A','B']:
            done=pool.map(compute,[(job,begin+1800)for job in jobs if job[0]==phase],chunksize=1)
            if not all(done):raise RuntimeError('Truncated group retained. Review support before scoring.')
            if phase=='A':old_control()
    print('All jobs complete',len(jobs)*4,'elapsed',time.monotonic()-begin,flush=True)
