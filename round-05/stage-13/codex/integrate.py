"""B. Offline continuation from exact prior words with no inter-segment reset."""
from pathlib import Path
import os,hashlib,subprocess,csv,sys,ctypes as ct,json,time,platform
from multiprocessing import get_context
import numpy as np
import run as old
from run import P,cache,A,B,C,hashes
src=Path(os.environ.get('SRC12',P.parent/'codex')).resolve()
starts=np.fromfile('inputs/states.bin',dtype='<f8').reshape(2,4,4)
ns=(96000,128000)
rows=('CP','CK','NP','NK')
def init():
    lib=ct.CDLL(str(Path('src/restart.so').resolve()))
    assert lib.bytes12()==32
    lib.restart13.argtypes=[ct.c_void_p,ct.c_int,ct.c_int]+[ct.c_void_p]*8
    lib.restart13.restype=ct.c_int
    lib.probe12.argtypes=[ct.c_void_p,ct.c_int,ct.c_double,ct.c_int,ct.c_void_p];lib.probe12.restype=None
    return lib
def buf(j):
    g=np.fromfile(cache/f'{1300+j}.cells',dtype=np.uint8)
    assert g.size==10240*23*6*16 and hashlib.sha256(g).hexdigest()==hashes[j][:64]
    return g
def handoff(n,team):
    k=ns.index(n)
    return np.repeat(starts[k,2*team:2*team+2],2,axis=0).copy()
def step(lib,n,j,g,q,bad):
    snap=np.full((64,4,4),np.nan);peaks=np.zeros(4);cnt=np.zeros(4,dtype=np.int32)
    ok=lib.restart13(g.ctypes.data,n,j,*[x.ctypes.data for x in (A,B,C,q,snap,peaks,bad,cnt)])
    assert ok==0 and np.all(cnt[bad==0]==n)
    assert np.isfinite(snap[:,bad==0]).all() and q[bad==0].tobytes()==snap[-1,bad==0].tobytes()
    return snap,np.stack((cnt,bad,np.sqrt(peaks)),axis=1)
def preflight():
    import scipy
    print(platform.platform(),sys.version,scipy.__version__,np.__version__)
    print('Tableau',hashlib.sha256(A.tobytes()+B.tobytes()+C.tobytes()).hexdigest())
    assert hashlib.sha256(Path('inputs/states.bin').read_bytes()).hexdigest()=='c7e6d1e7c1a01802573f379ea021f3a8f12a2962e6d7e1df7d89a3f21d073399'
    with open('inputs/states.csv') as fp:
        for k,r in enumerate(csv.DictReader(fp)):
            assert r['id']==rows[k%4]+'_'+str(ns[k//4])
            assert starts[k//4,k%4].tobytes()==np.array([float.fromhex(r[w]) for w in ('x','y','px','py')]).tobytes()
    assert k==7
    subprocess.run(['sh',P/'compile.sh','-fPIC','-shared','-I',P,'src/restart.c','-o','src/restart.so'],check=True)
    lib=init();last=None
    for k,r in enumerate(list(csv.reader((P/'probes.csv').read_text().splitlines()))[1:]):
        seg,n,i,c,*expected=r
        if last!=seg:g=buf(int(seg)-1300);last=seg
        out=np.empty(12)
        lib.probe12(g.ctypes.data,int(i),float(c),int(n),out.ctypes.data)
        assert out.tobytes()==np.array(list(map(float.fromhex,expected))).tobytes()
    assert k==335
    print('336 sampler probes verified exactly')
    # Check against stored old first continuation segment with original frozen arithmetic.
    for n in ns:
        q=handoff(n,0);bad=np.zeros(4,np.int32)
        snap,st=step(lib,n,1,buf(1),q,bad)
        for i,a in [(0,'P'),(3,'K')]:
            z=np.load(src/'data'/f'{a}_{n}.npz',allow_pickle=False)
            assert q[i].tobytes()==z['state'][2,:,0].tobytes()
            assert snap[:,i].tobytes()==z['dense'][1,:,:,0].tobytes()
            assert st[i].tobytes()==z['records'][1].tobytes()
        print(n,'first segment: native edge, 64 interior samples and telemetry exact for P,K')
def job(a):
    n,team,deadline=a
    tic=time.monotonic();lib=init();q=handoff(n,team)
    bad=np.zeros(4,np.int32); path=[q.copy()];samples=[];stats=[];used=[]
    for j in range(1,200):
        if time.monotonic()>=deadline or bad.all(): break
        snap,record=step(lib,n,j,buf(j),q,bad)
        path.append(q.copy());samples.append(snap);stats.append(record);used.append(hashes[j][:64])
        if j%25==0 or j==199:print('N',n,'batch',team,'segments',j,'elapsed',round(time.monotonic()-tic,1),flush=True)
    assert stats
    path=np.stack(path);samples=np.stack(samples);stats=np.stack(stats)
    for h in range(4):
        add='PK'[h%2];seed=rows[team*2+h//2]
        stop=int(np.sum(stats[:,h,1]==0));count=min(stop+1,len(stats))
        assert stop==len(stats) or stats[stop,h,1]!=0
        with (Path('data')/f'{seed}_{add}_{n}.npz').open('xb') as f:
            np.savez_compressed(f,state=path[:stop+1,h],dense=samples[:stop,:,h],records=stats[:count,h],back=used[:count],
                n=n,seed=seed,addition=add,stop=1301+stop,timeout=bool(stop<199 and stop==len(stats)))
if __name__=='__main__':
    if sys.argv[1:]==['check']:preflight()
    else:
        assert sys.argv[1:]==['run'] and not list(Path('data').glob('*.npz'))
        t=time.monotonic()
        with get_context('fork').Pool(4) as pool:
            pool.map(job,[(n,s,t+1500) for n in ns[::-1] for s in (0,1)],chunksize=1)
        print('seconds',time.monotonic()-t)
