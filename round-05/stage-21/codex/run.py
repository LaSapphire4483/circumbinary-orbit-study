"""Independently advance all planned canonical and variational rows. No current Neon data."""
from engine import *
import concurrent.futures as futures
from functools import lru_cache
from collections import Counter
pub=F/'stage-21/shared'
src=F/'stage-20/codex'
archive=F/'stage-19/codex/raw'
entries=read(pub/'starts.csv')
tasks=list(csv.DictReader((pub/'plan.csv').open()))
specs={r.id:r for r in entries.itertuples()}
rows=np.fromfile(pub/'starts.bin','<f8').reshape(-1,4,4)
starts21={key:rows[v.offset//128] for key,v in specs.items()}
arms={**{f'r{a:02}':a for a in (0,1,4,8,16,24,32)},'early':33,'late':34}
lib=ct.CDLL(str(work/'phase.so'))
lib.stage21.argtypes=[ptr,i,i,i,i]+[ptr]*6
def first(key):
    z,n,t,v=starts21[key];return np.vstack((z,np.diag(units),v*units))
def pilot_inputs():
    assert len(set(t['run']for t in tasks))==len(tasks)==136
    for name,r in specs.items():
        a=starts21[name];assert sha(a.tobytes())==r.sha256
        assert same(a,np.array([vec(r,k) for k in ['z','n','t','v']]))
        z,n,t,v=a
        alpha=float.fromhex(r.alpha_hex)
        assert np.linalg.norm(v-(np.sqrt(1-alpha*alpha)*t+alpha*n))<2e-14
        assert abs(n@t)<2e-14 and np.max(abs(norm(a[1:])-1))<2e-14
        if r.phase=='ref':
            assert same(first(name),initial(r.center)) and alpha==centres.alpha[r.center]
        h=(z-cm)/units
        g=np.r_[h[:2]/norm(h[:2])**3,h[2:]]
        assert norm(g/norm(g)-n)<2e-14
        x,y,p,q=z-cm;mu=4*np.pi**2
        f=1/np.hypot(x,y);c=x*q-y*p
        ee=np.array([q*c/mu-x*f,-p*c/mu-y*f])
        a=1/(2*f-(p*p+q*q)/mu)
        assert abs(a-r.a)<1e-14 and abs(norm(ee)-r.e)<1e-14
        th=np.degrees(np.arctan2(ee[1],ee[0]));s=(x*p+y*q)/np.sqrt(a*mu)
        M=np.degrees(np.arctan2(s,1-1/(f*a))-s)
        assert abs(M-r.M_deg)<1e-10 and abs(th-r.varpi_deg)<1e-10
        orig=specs[f'j{r.center}_ref'];wrap=lambda d:(d+180)%360-180
        assert abs(wrap(10*(M-orig.M_deg)+2*(th-orig.varpi_deg)-r.dphi10))<1e-8
        assert abs(wrap(2*(th-orig.varpi_deg)-r.dtheta))<1e-8
    print('Exact starts, normalized basis and physical phases',len(rows))
def historic(job):
    a=job['arm'];j=specs[job['id']].center;n=int(job['n'])
    assert job['id'].endswith('_ref') and a in ['r00','r16','r32']
    if a=='r16':
        p=src/f'raw/pair_{j}_{n}.npz'
        with np.load(p)as z:
            assert z['complete']==1740 and z['rc']==0 and same(z['initial'][48:72].reshape(6,4),first(job['id']))
            x=z['half'].reshape(20,256,6,4);s=z['stats']
            guard=s[:,[8,9,10,11,12]].copy()
            proof=p
    else:
        name='Y'if a=='r00'else 'Yminus10'
        p=archive/f'{name}_{j}_{n}.npz'
        with np.load(p)as z:
            assert z['stopped']==1740 and same(z['initial'],first(job['id']))
            x=z['samples'];guard=z['stats'][:,:5].copy()
        proof=src/f'raw/pair_{j}_{n}.npz'
        with np.load(proof)as z:assert z['hash20'][int(a=='r32')]==sha(x.tobytes()) and z['complete']==1740 and not z['rc']
    assert (guard[:,4]==n).all() and np.isfinite(x).all()
    return x,guard,dict(path=str(p.relative_to(R)),file_hash=sha(p.read_bytes()),s20=str(proof.relative_to(R)),sha20=sha(proof.read_bytes()))
def step(z,g,k,arm,n):
    out=np.empty((256,6,4));audit=np.zeros(5)
    rc=lib.stage21(address(g),n,arm,k,256,*map(address,[A,B,C,z,out,audit]))
    if not rc:assert int(audit[4])==n and same(out[-1],z) and np.isfinite(out).all()
    return out,audit,rc
@lru_cache(None)
def blocks(k):return grid(1720+k)
def pilot():
    pilot_inputs()
    for n in (96000,128000):
        for key in ['r00','r16','r32','early','late']:
            job=dict(id='j3_ref',n=n,arm={'early':'r32','late':'r00'}.get(key,key))
            s0=first(job['id']);x,v,rc=step(s0,blocks(0),0,arms[key],n)
            old=historic(job)[0][0]
            print(n,key,rc,int((x.view('u8')!=old.view('u8')).sum()),flush=True)
            assert not rc and same(x,old)
    a=read(work/'local_check.csv');p=read(work/'pilot.csv')
    assert a.best.max()<1.e-6 and p.matrix.max()<1.e-7
    print('Kepler, local and zero switch checks pass',flush=True)
def trajectory(job):
    before=time.monotonic()
    key=job['run'];n=int(job['n']);j=specs[job['id']].center;arm=arms[job['arm']]
    reuse=int(job['allow_s20_reuse']);rc=0;identical='';record={}
    if reuse:
        data,trace,record=historic(job)
    else:
        p=first(job['id']);out=[];logs=[]
        for k in range(20):
            vals,diag,rc=step(p,blocks(k),k,arm,n);logs.append(diag)
            if rc:break
            out.append(vals)
        data=np.array(out).reshape(-1,256,6,4);trace=np.array(logs)
        if arm==16 and job['id'].endswith('_ref'):
            old,_,record=historic(job);identical=same(data,old)
        path=Path(f'raw/{key}.npz')
        if path.exists():raise RuntimeError('Do not overwrite '+str(path))
        np.savez(path,job=key,start=first(job['id']),samples=data,audit=trace,code=rc,complete=1720+len(data),n=n)
        if identical is False:raise RuntimeError('Original half mismatch '+key)
    assert np.max(trace[:,0])<=.44**2 and np.max(trace[:,1])<=.21**2
    return dict(**job,executed=1-reuse,stopped=1720+len(data),rc=rc,steps=int(trace[:,4].sum()),peak_e=np.sqrt(trace[:,0].max()),peak_h=np.sqrt(trace[:,1].max()),amin=trace[:,2].min(),amax=trace[:,3].max(),sample_hash=sha(data.tobytes()),exact=identical,
                path=record.get('path',''),file_hash=record.get('file_hash',''),s20=record.get('s20',''),sha20=record.get('sha20',''),seconds=round(time.monotonic()-before,3))
def produce():
    assert not Path('runs.csv').exists()
    pilot_inputs()
    for k in range(20):blocks(k)
    def priority(a):
        if a['id'].endswith('_ref') and a['arm']=='r16'and not int(a['allow_s20_reuse']):return 0
        return 1 if int(a['allow_s20_reuse']) else 2
    order=sorted(tasks,key=lambda a:(priority(a),-int(a['n'])))
    print(time.strftime('%FT%T%z'),'Begin',len(order),flush=True)
    with open('runs.csv','x') as h,futures.ThreadPoolExecutor(max_workers=4)as pool:
        for idx,res in enumerate(pool.map(trajectory,order)):
            if not idx:w=csv.DictWriter(h,res.keys());w.writeheader()
            w.writerow(res);h.flush()
            print(time.strftime('%FT%T%z'),idx+1,res['run'],res['stopped'],res['rc'],res['seconds'],flush=True)
    print('End',time.strftime('%FT%T%z'))
if __name__=='__main__':
    if sys.argv[1:]==['pilot']:pilot()
    elif sys.argv[1:]==['produce']:produce()
    else:raise ValueError('pilot or produce')
