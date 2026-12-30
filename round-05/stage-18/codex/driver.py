"""Two directions remain independent. Use only prior source states and immutable ephemerides."""
from pathlib import Path
import os,sys,subprocess,csv,hashlib,time,ctypes as ct,multiprocessing as mp,platform
import numpy as np,scipy
from scipy.integrate._ivp import dop853_coefficients as dc
root=Path(__file__).resolve().parents[1]
P=Path(os.getenv('EP12',root.parent/'stage-12/shared'))
Z=Path(os.getenv('EP15',root.parent/'stage-15/shared'))
K=Path(os.getenv('ARCH15',root.parent/'stage-15/codex'))
N=Path(os.getenv('N15',root.parent/'stage-15/neon'))
Old=Path(os.getenv('SRC14',root.parent/'stage-14/codex'))
cache=[Path(os.environ[v])for v in ('CACHE12','CACHE15')]
arms={'Y':'drop11','D':'both'};G=[96000,128000];seeds=['C96','C128','N96','N128'];H=15.496846586151104
a,b,c=[np.ascontiguousarray(x)for x in [dc.A[:12,:12],dc.B,dc.C[:12]]]
def digest(x):return hashlib.sha256(x).hexdigest()
hashes={int(f.split('.')[0]):h for root0 in (P,Z) for h,f in [r.split()for r in (root0/'cells.sha256').read_text().splitlines()]}
def grid(i):
    g=np.fromfile(cache[int(i>=1500)]/f'{i}.cells',dtype='u1')
    assert g.size==22609920 and digest(g)==hashes[i]
    return g
def build():
    subprocess.run(['sh',P/'compile.sh','-fPIC','-shared','-I',P,'src/lanes.c','-o','src/lanes.so'],check=True)
def library():
    z=ct.CDLL(str(Path('src/lanes.so').resolve()));ptr=ct.c_void_p;i=ct.c_int
    assert z.bytes12()==32
    for f in (z.segment15,z.segment16):f.argtypes=[ptr,i,i,i]+[ptr]*8;f.restype=i
    z.interior15.argtypes=[ptr,i,ptr];z.interior15.restype=None
    z.velocity15.argtypes=[ptr,ptr,i,i,ptr];z.velocity15.restype=i
    z.probe12.argtypes=[ptr,i,ct.c_double,i,ptr];z.probe12.restype=None
    return z
def load(p):return np.load(p,allow_pickle=False)
def old(group,n):return load(Old/'data'/f'{arms[group]}_{n}.npz')
def own(group,n):return load(K/'data'/f'{arms[group]}_{n}.npz')
def neon(group,n):return load(N/'data/b2_states'/f'b15_b2_{arms[group]}_rk8_kahan_{n}.npz')
def read(group):
    f=Path('inputs/states.bin').read_bytes()
    assert digest(f)=='ac14051cbe3fda276e565ea73d90d8c40ac5aee27b6c01542023f6784c3e3324'
    x=np.frombuffer(f,'<f8').reshape(2,4,4)['YD'.index(group)].copy()
    for j in range(4):
        v=own(group,G[j%2])['state'][0] if j<2 else neon(group,G[j%2])['planet_edges'][0]
        assert v.tobytes()==x[j].tobytes()
    return x
def segment(so,g,n,arm,x,m=256):
    assert x.flags.c_contiguous and x.shape in [(1,4),(4,4)] and x.dtype==np.float64
    k=len(x);samples=np.empty((m,k,4));bad=np.zeros(k,'i4');steps=bad.copy();peak=np.zeros(k)
    f=so.segment16 if k==4 else so.segment15
    assert f(g.ctypes.data,n,2+(arm=='D'),m,*[y.ctypes.data for y in (a,b,c,x,samples,peak,bad,steps)])==0
    for j in range(k):
        if bad[j]==0:
            assert steps[j]==n and samples[-1,j].tobytes()==x[j].tobytes() and np.isfinite(samples[:,j]).all()
    return samples,np.array([steps,bad,np.sqrt(peak)]).T
def native(job):
    arm,n=job;so=library();k=G.index(n)
    for i,m in [(1499,64),(1500,256)]:
        src=old(arm,n) if i==1499 else own(arm,n)
        if i==1499:
            x=np.tile(src['state'][-2,:,0],(4,1));r=src['dense'][-1,:,:,0];stat=src['records'][-1]
        else:x=read(arm);r=src['dense'][0];stat=src['records'][0]
        st=time.monotonic();g=grid(i);w=x.copy()
        snap,rec=segment(so,g,n,arm,w,m);elapsed=time.monotonic()-st
        ok=snap[:,k].tobytes()==r.tobytes() and rec[k].tobytes()==stat.tobytes()
        print('native',arm,n,i,'exact',ok,'max',abs(snap[:,k]-r).max(),'sec',round(elapsed,3),flush=True)
        assert ok
        for j in (range(4) if i==1500 else [k]):
            st=time.monotonic()
            one,r2=segment(so,g,n,arm,x[j:j+1].copy(),m)
            assert one[:,0].tobytes()==snap[:,j].tobytes() and rec[j].tobytes()==r2[0].tobytes()
        print('scalar matches',arm,n,i,flush=True)
jobs=[(group,n)for group in ('D','Y')for n in G[::-1]]
if __name__=='__main__':
    assert sys.argv[1]=='check'
    print(platform.platform(),sys.version,np.__version__,scipy.__version__)
    print(subprocess.check_output(['gcc','--version'],text=True).splitlines()[0])
    print('tableau',digest(a.tobytes()+b.tobytes()+c.tobytes()))
    build()
    with mp.get_context('fork').Pool(4)as pool:pool.map(native,jobs)
