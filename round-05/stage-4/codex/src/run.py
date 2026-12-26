from pathlib import Path
import numpy as np,time,os,ctypes as C,json,csv,hashlib,sys
from multiprocessing import Pool
from numpy.ctypeslib import ndpointer
for line in Path('seal.txt').read_text().splitlines()[1:]:
    h,name=line.split()
    assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==h
d=Path('results')
cal=json.loads(Path('inputs/v1_calibration.json').read_text())
T=cal['t_end']; H=T/1500;mu=4*np.pi**2; A=cal['a_p_res'];V=np.sqrt(mu/A)
lib=C.CDLL(str(Path('src/libplanar.so').resolve()))
arr=ndpointer(np.float64,flags='C_CONTIGUOUS')
lib.block.argtypes=[arr,C.c_double,C.c_int,C.c_int,C.c_int,arr]
lib.block.restype=C.c_int
r=list(csv.DictReader(open('inputs/v1_16phase_initial_states.csv')))[7]
assert int(r['phase_idx'])==7
units=np.array([A,A,V,V])
eps=np.array([1e-10,1e-9,1e-10,1e-9])
period=np.array([1,1,4,4])
def init(kep):
    p=np.zeros((10,4))
    for j,name in enumerate(['s1','s2','out','p']):
        p[j]=[float(r[name+'_'+key]) for key in ['x','y','vx','vy']]
    if kep:
        p[3]-=p[:2].mean(axis=0);p[:3]=0.
    p[4:]=p[3];p[4:6,0]+=[1.e-10,-1.e-10];p[6:,0]+=eps*A
    return p
def grow(p):return np.linalg.norm((p[6:]-p[3])/units,axis=1)
def pilot():
 for kep in [True,False]:
    p=init(kep); q=p.copy();t=time.monotonic()
    for sign in [1,-1]:
        for i in range(3):
            assert not lib.block(q,sign*H/32000,32000,1600,kep,np.empty((1600,6,4)))
    print('pilot',kep,'per block', (time.monotonic()-t)/6,'return',abs(q-p).max(),flush=True)
    assert abs(q-p).max()<1e-6
def run(task):
    name,n,ns,limit=task
    kep=name=='kepler'; begin=time.time()
    if begin>limit-90:return 'unrun'
    p=init(kep);ref=grow(p)
    factor=np.exp(.5*H/cal['tau_ab_4b_cal']) if name in ['coarse','fine'] else 1.
    scale=np.array([factor,factor,factor**-.5,factor**-.5])
    def kick():
        if factor!=1:
            center=p[:2].mean(axis=0)
            p[:2]=center+(p[:2]-center)*scale
    pts=np.empty((1501,10,4));pts[0]=p
    logs=np.full((1500,4),np.nan)
    raw=np.lib.format.open_memmap(d/(name+'.npy'),mode='w+',dtype='float64',shape=(1500,ns,6,4))
    status='finished'; m=0
    for i in range(1500):
        if time.time()>limit-6:status='time';break
        kick()
        rc=lib.block(p,H/n,n,ns,kep,raw[i])
        if rc:status='invalid_'+str(rc);break
        kick()
        m=i+1
        g=grow(p); flag=m%period==0
        if not np.all(g>0):status='zero';break
        logs[i,flag]=np.log(g[flag]/ref[flag])
        p[6:][flag]=p[3]+(p[6:][flag]-p[3])*(eps[flag]/g[flag])[:,None]
        ref[flag]=grow(p)[flag]
        pts[m]=p
        if m%300==0:print(name,m,round(time.time()-begin,2),flush=True)
    raw.flush()
    np.savez_compressed(d/(name+'.npz'),states=pts[:m+1],loggrowth=logs[:m],n=n,ns=ns,t=H*np.arange(m+1),factor=factor,status=status,elapsed=time.time()-begin)
    print(name,status,m,round(time.time()-begin,2),flush=True)
    return status
if __name__=='__main__':
    if sys.argv[1]=='pilot':pilot()
    else:
        start=time.time();limit=start+720
        print('start',start,flush=True)
        with Pool(4) as w:
            print(w.map(run,[(name,n,ns,limit) for name,n,ns in [('coarse',32000,1600),('fine',64000,3200),('static',32000,1600),('kepler',32000,1600)]]))
        print('done',time.time(),flush=True)
