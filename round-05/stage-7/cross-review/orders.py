"""Post-exchange change of spatial truncation only. Old tables and frozen source remain untouched."""
import os,sys,tempfile,subprocess
from pathlib import Path
base=Path(__file__).resolve().parent
os.chdir(base.parent/'codex')
sys.path.insert(0,'src')
from maprun import *
from events import event
import pandas as pd
save=base/'orders'
D=base.parent/'neon/data/p2_states'
h=np.load(D/'pre1230_own_p06.npz')['states']
tail=np.load(D/'late_own_p06_w0_tol13.npz')['states']
q=np.concatenate([h[:-1],tail])
k=1451
past=measures(q[:k])[0][:,0]
def run1(args):
    L,n,library,deadline=args
    start=time.monotonic()
    p=initial(q[k]);lib=ct.CDLL(library);lib.segment.argtypes=[A,Dtype,I,I,I,A,A,J];lib.segment.restype=I
    out=np.empty((1600,7,4));err=np.zeros(1);bad=np.zeros(7,np.int32)
    weight=np.hanning(1600);weight/=weight.sum()
    states=[p[[0,1,2,5]]];smooth=[];peak=[];status='ok'
    for i in range(k,1467):
        if time.monotonic()>=deadline:status='timeout';break
        kick(p,H);assert lib.segment(p,H/n,n,i,4,out,err,bad)==0
        if bad[5]:status='guard';break
        kick(p,H);states.append(p[[0,1,2,5]])
        zz=measures(out[:,[0,1,2,5]])[0][:,0]
        smooth.append(weight@zz);peak.append(abs(zz).max())
    st=np.array(states)
    np.savez_compressed(save/f'L{L}_{n}.npz',states=st,smooth=smooth,peak=peak,status=status,failed=bad,err=err)
    v=np.r_[past,measures(st)[0][:,0]];t=np.arange(len(v))*H
    raw=event(v,t)[0];ts=t.copy();ts[k+1:]-=.5*H
    hann=event(np.r_[v[:k+1],smooth],ts)[0]
    angle=np.unwrap(np.angle(v*v));a=np.degrees(angle-np.median(angle[(t>=6000)&(t<=12000)]))
    gap=np.linalg.norm(st[:,3,:2]-q[k:k+len(st),3,:2],axis=1)
    return dict(L=L,n=n,status=status,raw=raw,edge=round(raw/H) if np.isfinite(raw) else np.nan,hann=hann,
            angle1459=a[1459] if len(a)>1459 else np.nan,end_angle=a[-1],peak_e=max(peak,default=np.nan),guard=bad[5],
            residual=err[0],first_gap=gap[1] if len(gap)>1 else np.nan,max_gap=max(gap),seconds=time.monotonic()-start)
Dtype=ct.c_double
if __name__=='__main__':
    save.mkdir(exist_ok=True)
    deadline=time.monotonic()+116
    levels=[6,8,10,20];steps=[256000,128000,64000,32000]
    src=Path('src/map1.c').read_text()
    assert src.count('for(int j=9;j>=0;j--')==1
    with tempfile.TemporaryDirectory() as root:
        libs={}
        for L in levels:
            libs[L]=str(Path(root)/f'L{L}.so')
            body=src.replace('for(int j=9;j>=0;j--',f'for(int j={L//2-1};j>=0;j--')
            subprocess.run(['gcc','-O3','-march=native','-fno-math-errno','-ffp-contract=off','-fPIC','-shared','-Isrc','-x','c','-','-o',libs[L],'-lm'],input=body.encode(),check=True)
        with get_context('fork').Pool(4) as pool:
            runs=pool.map(run1,[(L,n,libs[L],deadline) for n in steps for L in levels],chunksize=1)
    a=pd.DataFrame(runs).sort_values(['L','n'])
    a.to_csv(base/'orders.csv',index=False);print(a.to_string(index=False))
    assert (a.status=='ok').all()
    for n in steps:
        st=np.load(save/f'L20_{n}.npz')['states']
        for L in levels:assert np.array_equal(st[:,:3],np.load(save/f'L{L}_{n}.npz')['states'][:,:3])
        if n<=64000:assert np.array_equal(st,np.load(base/'replays'/f'p06_13_{n}.npz')['states'][:,[0,1,2,5]])
    print('All massive histories matched bitwise at equal step size. L20 reproduces both original runs.')
