"""Post hoc direct-vector check. Score after primary freeze, separate directory."""
from orbit import *
from pathlib import Path
import itertools
def norm(x):return np.linalg.norm(x,axis=-1)
path=Path('diag')
def starts():
    raw=np.fromfile('inputs/starts.bin','<f8').reshape(8,4)[:4];out=[];meta=[]
    for j,r in enumerate(raw):
        sign0=(raw[2*(j//2)]-raw[2*(j//2)+1])/units
        v=sign0/norm(sign0)
        for amp in [1.e-8,1.e-7]:
            b=np.stack([r-(amp*v)*units,r+(amp*v)*units])
            da=(b[1]-b[0])/units
            meta.append(dict(base=j,eps=amp,step=norm(da),orientation=norm(da/norm(da)-v)))
            out.extend(b)
    return np.stack(out).reshape(4,4,4),meta
def run(job):
    j,n,deadline=job
    so=library();x=starts()[0][j].copy()
    edges=[x.copy()];samples=[];stats=[]
    for i in range(1720,1740):
        if time.monotonic()>deadline:break
        s,w=segment(so,grid(i),n,'Y',x);stats.append(w)
        if w[:,1].any():break
        samples.append(s);edges.append(x.copy())
    with (path/f'base{j}_{n}.npz').open('xb') as f:
        np.savez(f,base=j,n=n,edges=edges,dense=samples,stats=stats,timeout=time.monotonic()>deadline)
    print('stored',j,n,'segments',len(samples),flush=True)
if __name__=='__main__':
    assert len(sys.argv)==2 and sys.argv[1]=='integrate'
    subprocess.run(['sha256sum','--quiet','-c','scored.sha256'],check=True)
    t=time.monotonic()
    with mp.get_context('fork').Pool(4) as pool:pool.map(run,[(j,n,t+600) for n in G[::-1] for j in range(4)],chunksize=1)
    print('elapsed',time.monotonic()-t)
