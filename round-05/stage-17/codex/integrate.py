"""Run exactly the published Stage 17 cells. Stream untouched raw sample arrays to disk."""
from check import *
from collections import defaultdict
from datetime import datetime
def now():return datetime.now().astimezone().isoformat(timespec='seconds')
def readinput(r):
    return np.fromfile('inputs/'+r['file'], '<f8', count=4,offset=int(r['offset']))
rows=list(csv.DictReader(open('inputs/plan.csv')))
def batches():
    assert len(rows)==len(set(r['id'] for r in rows))==144 and sum(int(r['total_steps']) for r in rows)==537600000
    groups=defaultdict(list)
    for r in rows:
        n=int(r['steps_per_segment']);i=int(r['start']);j=int(r['stop'])
        assert r['arm']=='Y' and n in G and int(r['source_steps'])==128000 and int(r['total_steps'])==n*(j-i)
        groups[(r['study'],i,j,n)].append(r)
    tasks=[]
    for (study,i,j,n),ls in groups.items():
        assert len(ls)==(4 if study=='B1' else 64)
        for f in range(0,len(ls),4):
            tasks.append((study,i,j,n,ls[f:f+4]))
    return sorted(tasks,key=lambda u:(u[0],u[1],-u[3]))
def work(job):
    (study,i,j,n,ls),time0,deadline=job
    so=library();orig=np.array([readinput(r) for r in ls])
    st=orig.copy();L=j-i;tag=ls[0]['id'];times=time.monotonic()
    states=np.full((L+1,4,4),np.nan);states[0]=st
    samples=np.full((L,256,4,4),np.nan);stats=np.full((L,4,3),np.nan)
    live=np.ones(4,dtype=bool);valid=np.zeros(4,int);tmo=False
    for k in range(L):
        if time.monotonic()>=deadline:tmo=True;break
        g=grid(i+k)
        raw,rec=segment(so,g,n,'Y',st,256)
        stats[k,live]=rec[live];live&=rec[:,1]==0
        states[k+1,live]=st[live];samples[k][:,live]=raw[:,live]
        st[~live]=orig[~live];valid+=live
        if (k+1)%20==0 or not live.all():
            print(now(),tag,k+1,'/',L,'elapsed',round(time.monotonic()-time0,1),flush=True)
        if not live.any():break
    for h,r in enumerate(ls):
        v=valid[h];A=states[:v+1,h];B=samples[:v,:,h];C0=stats[:,h];C0=C0[np.isfinite(C0[:,0])]
        assert A[1:].tobytes()==B[:,-1].tobytes()
        ok=-1
        if r['native_for']=='C':
            with previous(r['seed']) as f:
                u=i-1500
                ok=int(v==L and A.tobytes()==f['state'][u:].tobytes() and B.tobytes()==f['dense'][u:].tobytes() and C0.tobytes()==f['stats'][u:].tobytes())
        p=Path('data')/(r['id']+'.npz')
        assert not p.exists()
        tmp=p.with_suffix('.part')
        with tmp.open('wb') as f:
            np.savez(f,state=A,dense=B,stats=C0,stop=i+v,timeout=bool(tmo and len(C0)==v),native_check=ok,blocks=[hashes[e] for e in range(i,i+len(C0))],**{"plan_"+k:v for k,v in r.items()})
        tmp.replace(p)
    print(now(),'saved',tag,len(ls),'paths',round(time.monotonic()-times,1),'s',flush=True)
if __name__=='__main__':
    subprocess.run(['sha256sum','-c','--quiet','registration.sha256'],check=True)
    s=Path('records/pilot.log').read_text()
    assert s.count('scalar validation passed')==2 and 'Checked 200 original + 400 extension blocks' in s and digest(Path('src/lanes.so').read_bytes()) in s
    tasks=batches();t0=time.monotonic()
    print(now(),'started',len(tasks),'batches',flush=True)
    with mp.get_context('fork').Pool(4) as pool:
        pool.map(work,[(task,t0,t0+3300.) for task in tasks],chunksize=1)
    print(now(),'all batches returned, elapsed',time.monotonic()-t0,flush=True)
