import os,subprocess,ctypes as ct,time,json,hashlib,sys,pathlib
from pathlib import Path
import numpy as np
from scipy.integrate._ivp import dop853_coefficients as dc
from multiprocessing import get_context
P=Path(os.environ.get('EP12','../shared')).resolve()
cache=Path(os.environ['CACHE12']).resolve()
sys.path.insert(0,str(P))
from expand import anchor
hashes=(P/'cells.sha256').read_text().splitlines()
start=np.load('inputs/p2_p09_L20_w11_1000_tol13.npz')['states'][70]
assert np.array_equal(anchor()[0,:,:,0],start[:3])
A=np.ascontiguousarray(dc.A[:12,:12]);B=np.ascontiguousarray(dc.B);C=np.ascontiguousarray(dc.C[:12])
def compile_all():
    for ext in [0,1]:
        co=[f'-DPAIR={ext}']
        subprocess.run(['sh',P/'compile.sh',*co,'-fPIC','-shared','-I',P,'src/factor.c','-o',f'src/run{ext}.so'],check=True)
def run(job):
    n,ext,maxseg,limit,save=job
    t=time.monotonic()
    so=ct.CDLL(str(Path(f'src/run{ext}.so').resolve()))
    names=['drop10','drop11'] if ext else ['full','both'];m=len(names)
    dt=np.float64
    fn=so.segment14;v=ct.c_void_p;fn.argtypes=[v,ct.c_int,ct.c_int]+[v]*8;fn.restype=ct.c_int
    assert so.bytes12()==np.dtype(dt).itemsize*4
    q=np.array([start[3]]*m,dtype=dt)
    paths=[q.copy()];samples=[];stats=[];used=[]
    bad=np.zeros(m,np.int32)
    for j in range(maxseg):
        if time.monotonic()>=limit:break
        buf=np.fromfile(cache/f'{1300+j}.cells',dtype='u1')
        assert buf.size==10240*23*6*16 and hashlib.sha256(buf).hexdigest()==hashes[j][:64]
        used.append(hashes[j][:64])
        peak=np.zeros(m);cnt=np.zeros(m,np.int32);snap=np.zeros((64,m,4),dtype=dt)
        assert fn(buf.ctypes.data,n,j,*[x.ctypes.data for x in [A,B,C,q,snap,peak,bad,cnt]])==0
        assert np.isfinite(q[bad==0]).all() and np.isfinite(snap[:,bad==0]).all() and (cnt[bad==0]==n).all()
        assert np.array_equal(q[bad==0],snap[-1,bad==0])
        stats.append(np.stack([cnt,bad,np.sqrt(peak)],axis=1));samples.append(snap);paths.append(q.copy())
        if save and (j+1)%25==0:print(n,ext,j+1,round(time.monotonic()-t,1),'s',flush=True)
        if bad.all():break
    paths=np.stack(paths);samples=np.stack(samples);stats=np.stack(stats)
    if save:
        for i,name in enumerate(names):
            stop=int(np.sum(stats[:,i,1]==0))
            d=paths[:stop+1,i,:];s=samples[:stop,:,i,:]
            def split(x):
                hi=x.astype('f8');return np.stack([hi,(x-hi).astype('f8')],axis=-1)
            used_count=min(stop+1,len(stats))
            out=Path('data')/f'{name}_{n}.npz'
            with out.open('xb') as fp:
                np.savez_compressed(fp,state=split(d),dense=split(s),n=n,name=name,records=stats[:used_count,i],end=1300+stop,timeout=len(stats)<maxseg and not bad[i],back=used[:used_count])
    return paths,samples,stats
if __name__=='__main__':
    compile_all()
    if sys.argv[1]=='pilot':
        for g in [0,1]:
            t=time.monotonic();q,s,st=run((96000,g,1,t+60,False))
            assert (st[:,:,1]==0).all();print(g,'setup test ok',round(time.monotonic()-t,2))
    else:
        assert sys.argv[1]=='run' and not list(Path('data').glob('*.npz'))
        starttime=time.monotonic();limit=starttime+1200
        jobs=[(n,g,200,limit,True)for n in (128000,96000)for g in [1,0]]
        with get_context('fork').Pool(4) as pool:pool.map(run,jobs,chunksize=1)
        print('timespan',time.monotonic()-starttime)
