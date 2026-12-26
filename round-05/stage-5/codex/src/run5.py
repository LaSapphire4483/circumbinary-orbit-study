"""Run from Stage 5 Codex directory. Numerical arrays use AU, years, solar masses."""
import csv,sys,os,time,json,hashlib,ctypes as ct
from pathlib import Path
from multiprocessing import Pool
import numpy as np
from numpy.ctypeslib import ndpointer
d=Path('results'); d.mkdir(exist_ok=True)
for line in Path('prereg.sha256').read_text().splitlines():
    h,k=line.split(maxsplit=1)
    assert hashlib.sha256(Path(k).read_bytes()).hexdigest()==h
cal=json.loads(Path('inputs/v1_calibration.json').read_text())
T=cal['t_end']; H=T/1500;A=cal['a_p_res'];mu=4*np.pi**2;V=(mu/A)**.5;scale=np.array([A,A,V,V])
lib=ct.CDLL(str(Path('src/dev.so').resolve()))
arr=ndpointer(np.float64,flags='C_CONTIGUOUS')
lib.advance.argtypes=[arr,arr,ct.c_int,ct.c_double,ct.c_int,ct.c_int,arr]
lib.force_test.argtypes=[arr]+[ct.c_double]*3
lib.force_test.restype=None
# tangents, deviation coordinates (Neon settings then P4), ordinary neighbors
eps=np.array([1.,1.,1e-10,1e-12,1e-10,1e-12,1e-10,1e-9,1e-10,1e-9,1e-10,1e-12,1e-10,1e-12])
lag=np.array([1,32,6,6,32,32,1,1,4,4,6,6,32,32])
def init(id,kep):
    row=list(csv.DictReader(open('inputs/v1_16phase_initial_states.csv')))[id]
    assert int(row['phase_idx'])==id
    p=np.zeros((10,4));w=np.zeros_like(p)
    for j,name in enumerate(['s1','s2','out','p']):
        p[j]=[float(row[name+'_'+key]) for key in ['x','y','vx','vy']]
    if kep:
        p[3]-=p[:2].mean(axis=0);p[:3]=0.
    p[4:]=p[3];p[4:6,0]+=[1.e-10,-1.e-10];p[6:,0]+=eps[10:]*A;w[:,0]=eps[:10]*A
    return p,w
def forcecheck():
    from decimal import Decimal as D,getcontext
    getcontext().prec=65
    def acc(x,y):
        x,y=D(x),D(y)
        s=x*x+y*y
        return -x/(s*s.sqrt()),-y/(s*s.sqrt())
    rng=np.random.default_rng(513); worst=0
    for _ in range(100):
        x,y=rng.normal(size=2)
        w=np.zeros((10,4));w[2:,:2]=rng.normal(size=(8,2))*10.**rng.uniform(-15,-3,size=(8,1))
        lib.force_test(w,x,y,1.)
        a,b=acc(x,y)
        for dx,dy,u,v in w[2:]:
            c,e=acc(D(x)+D(dx),D(y)+D(dy))
            truth=np.array([float(c-a),float(e-b)])
            worst=max(worst,np.linalg.norm(truth-[u,v])/np.linalg.norm(truth))
    print('force relative error',worst,flush=True);assert worst<1.e-12
def pilot():
    forcecheck()
    for kep,full in [(1,1),(0,1),(0,0)]:
        p,w=init(7,kep);orig=p.copy();out=np.empty((1600,6,4))
        st=time.time()
        for sign in [1]*4+[-1]*4:
            assert not lib.advance(p,w,32000,sign*H/32000,kep,full,out)
        print(kep,full,'sec/block',round((time.time()-st)/8,5),'return',abs(p[:6]-orig[:6]).max(),flush=True)
        assert abs(p[:6]-orig[:6]).max()<1e-6
def run(job):
    name,id,n,deadline=job
    st=time.time()
    if st>=deadline-90:return 'unrun'
    kep=name=='kepler';full=id==7
    p,w=init(id,kep); L=14 if full else 2
    f=1. if name in ['kepler','static'] else np.exp(.5*H/cal['tau_ab_4b_cal'])
    coeff=np.array([f,f,f**-.5,f**-.5])
    def kick():
        if f!=1:
            center=p[:2].mean(axis=0);p[:2]=center+(p[:2]-center)*coeff
    def norms():
        if full:return np.linalg.norm(np.vstack((w,p[6:]-p[3]))/scale,axis=1)
        return np.linalg.norm(w[:2]/scale,axis=1)
    output=np.empty((1600,6,4)); logs=np.full((1500,L),np.nan)
    p0=norms(); amps=logs.copy()
    hist=np.zeros((1501,6,4));hist[0]=p[:6];direc=np.zeros((1501,L,4))
    status='finished';m=0
    raw=None
    if not full:raw=np.lib.format.open_memmap(d/f'{name}.npy',mode='w+',dtype='float64',shape=(1500,1600,6,4))
    for i in range(1500):
        if time.time()>deadline-5:status='timeout';break
        kick()
        rc=lib.advance(p,w,n,H/n,int(kep),int(full),output)
        if rc:status='invalid_'+str(rc);break
        kick()
        g=norms()
        if not np.all((g>0)&np.isfinite(g)):status='bad_norm';break
        due=((i+1)%lag[:L]==0)|(i==1499)
        logs[i,due]=np.log(g[due]/p0[due]);amps[i]=g
        for j in np.where(due)[0]:
            if j<10:w[j]*=eps[j]/g[j]
            else:p[j-4]=p[3]+(p[j-4]-p[3])*(eps[j]/g[j])
        p0[due]=norms()[due]
        m=i+1;hist[m]=p[:6]
        direc[m]=np.vstack([w,p[6:]-p[3]])[:L]
        if raw is not None:raw[i]=output
        if m%300==0:print(name,m,round(time.time()-st,2),flush=True)
    if raw is not None:raw.flush()
    np.savez_compressed(d/f'{name}.npz',phase=id,n=n,states=hist[:m+1],offsets_after=direc[1:m+1],logs=logs[:m],norms_before=amps[:m],lag=lag[:L],eps=eps[:L],t=H*np.arange(m+1),status=status,elapsed=time.time()-st)
    print(name,status,m,round(time.time()-st,2),flush=True)
    return status
if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='pilot':pilot();sys.exit()
    offset=time.time()
    if mode=='primary':
        (d/'start.txt').write_text(str(offset))
        jobs=[('fine',7,64000),('coarse',7,32000),('kepler',7,32000),('static',7,32000)]
    elif mode=='extend':
        assert json.load(open(d/'decision.json'))['advance']
        jobs=[(f'p{i}_{n}',i,n) for n in [64000,32000] for i in [0,15]]
    else:raise ValueError(mode)
    deadline=float((d/'start.txt').read_text())+720
    print(mode,offset,'deadline',deadline,flush=True)
    with Pool(4) as pool:print(pool.map(run,[(*j,deadline) for j in jobs]))
    print('batch seconds',time.time()-offset)
