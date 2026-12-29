"""Production driver. Use only the native Stage 14 arms and published ephemerides."""
from pathlib import Path
import time,os,ctypes as ct,hashlib,numpy as np,sys,csv,platform,subprocess
from multiprocessing import get_context
import scipy
from scipy.integrate._ivp import dop853_coefficients as dc
P=Path(os.environ.get('EP12','../../stage-12/shared')).resolve()
Z=Path(os.environ.get('EP15','../shared')).resolve()
R=Path(os.environ.get('SRC14','../../stage-14/codex')).resolve()
sys.path.insert(0,str(Z))
from extend import anchor,base
clock=np.concatenate([base.anchor()[::65],anchor()[65::65]])[...,0].copy()
hashes={int(w.split('.')[0]):h for f in [P,Z]for h,w in [r.split() for r in (f/'cells.sha256').read_text().splitlines()]}
a=np.ascontiguousarray(dc.A[:12,:12]);weights=np.ascontiguousarray(dc.B);c=np.ascontiguousarray(dc.C[:12])
ns=(96000,128000)
arms=['full','drop10','drop11','both']
spec={'full':(1382,4,32000),'drop10':(1421,4,32000),'drop11':(1500,400,256),'both':(1500,400,256)}
def build():
    subprocess.run(['sh',P/'compile.sh','-fPIC','-shared','-I',P,'src/stage.c','-o','src/stage.so'],check=True)
def library():
    lib=ct.CDLL(str(Path('src/stage.so').resolve()))
    assert lib.bytes12()==32
    v=ct.c_void_p;i=ct.c_int
    lib.segment15.argtypes=[v,i,i,i]+[v]*8;lib.segment15.restype=i
    lib.probe12.argtypes=[v,i,ct.c_double,i,v];lib.probe12.restype=None
    lib.interior15.argtypes=[v,i,v];lib.interior15.restype=None
    lib.velocity15.argtypes=[v,v,i,i,v];lib.velocity15.restype=i
    return lib
def grid(seg):
    p=Path(os.environ['CACHE12' if seg<1500 else 'CACHE15'])/f'{seg}.cells'
    g=np.fromfile(p,dtype='u1')
    assert g.size==10240*23*6*16 and hashlib.sha256(g).hexdigest()==hashes[seg]
    return g
def old(arm,n):
    p=R/f'data/{arm}_{n}.npz'
    z=np.load(p,allow_pickle=False)
    assert z['n']==n and str(z['name'])==arm and z['end']==1500 and not z['timeout']
    return z
def segment(lib,g,n,arm,rate,x):
    snap=np.empty((rate,4));peak=np.zeros(1);bad=np.zeros(1,np.int32);steps=bad.copy()
    assert lib.segment15(g.ctypes.data,n,arms.index(arm),rate,*[y.ctypes.data for y in (a,weights,c,x,snap,peak,bad,steps)])==0
    if bad[0]==0:
        assert steps[0]==n and np.isfinite(snap).all() and x.tobytes()==snap[-1].tobytes()
    return snap,(int(steps[0]),int(bad[0]),float(np.sqrt(peak[0])))
def probes(lib):
    for root,expected in ((P,336),(Z,528)):
        last=None
        for k,(seg,n,i,fr,*values)in enumerate(list(csv.reader((root/'probes.csv').open()))[1:]):
            if seg!=last:g=grid(int(seg));last=seg
            out=np.empty(12)
            lib.probe12(g.ctypes.data,int(i),float(fr),int(n),out.ctypes.data)
            assert out.tobytes()==np.array(list(map(float.fromhex,values))).tobytes()
        assert k+1==expected
        print('probes',expected,'exact',12*expected)
def preflight():
    print(platform.platform(),sys.version,np.__version__,scipy.__version__)
    print(next(s for s in Path('/proc/cpuinfo').read_text().splitlines()if s.startswith('model name')))
    print(subprocess.check_output(['gcc','--version'],text=True).splitlines()[0])
    print((P/'compile.sh').read_text())
    for root in (P,Z,R):subprocess.run(['sha256sum','--quiet','-c','MANIFEST.sha256'],cwd=root,check=True)
    assert len(hashes)==600 and clock.shape==(601,3,4)
    for fine in [False,True]:
        assert base.anchor(fine)[-1].tobytes()==anchor(fine)[0].tobytes()
    print('tableau',hashlib.sha256(a.tobytes()+weights.tobytes()+c.tobytes()).hexdigest())
    build();lib=library();probes(lib)
    for n in ns:
        for arm in arms:
            seg=spec[arm][0] if arm in arms[:2] else 1499
            d=seg-1300;z=old(arm,n)
            x=z['state'][d,:,0].copy()
            snaps,record=segment(lib,grid(seg),n,arm,spec[arm][2],x)
            for label,raw,check in [('edge',x,z['state'][d+1,:,0]),('samples',snaps[spec[arm][2]//64-1::spec[arm][2]//64],z['dense'][d,:,:,0]),('stats',np.array(record),z['records'][d])]:
                ok=raw.tobytes()==check.tobytes()
                print(n,arm,seg,label,ok,'max',np.max(abs(raw-check)))
                assert ok
    print('passed')
def run(job):
    n,arm,limit=job
    tic=time.monotonic()
    lib=library();start,legs,rate=spec[arm];src=old(arm,n)
    x=src['state'][start-1300,:,0].copy()
    path=[x.copy()];inside=[];stats=[];used=[];timeout=False
    for s in range(start,start+legs):
        if time.monotonic()>=limit:timeout=True;break
        g=grid(s)
        snaps,record=segment(lib,g,n,arm,rate,x)
        stats.append(record);used.append(hashes[s])
        if record[1]:break
        inside.append(snaps);path.append(x.copy())
        if (s-start+1)%25==0 or s==start+legs-1:print(arm,n,'segments',s-start+1,'elapsed',round(time.monotonic()-tic,1),flush=True)
    stop=start+len(inside)
    if stop!=start+legs:print('stopped',arm,n,stop,stats[-1:] or [],'timeout',timeout,flush=True)
    with (Path('data')/f'{arm}_{n}.npz').open('xb')as fp:
        np.savez_compressed(fp,state=np.stack(path),dense=np.array(inside).reshape(-1,rate,4),
        records=np.array(stats).reshape(-1,3),back=used,n=n,arm=arm,start=start,stop=stop,rate=rate,timeout=timeout)
if __name__=='__main__':
    if sys.argv[1:]==['check']:preflight()
    else:
        assert sys.argv[1:]==['run'] and not list(Path('data').glob('*.npz'))
        tic=time.monotonic()
        jobs=[(n,arm,tic+1800)for arm in ['both','drop11','full','drop10'] for n in ns[::-1]]
        with get_context('fork').Pool(4)as pool:pool.map(run,jobs,chunksize=1)
        print('seconds',time.monotonic()-tic)
