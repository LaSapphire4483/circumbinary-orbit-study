from replay import head,initial,measures,kick,base,H,event
from maprun import A,I,J,get_context
import ctypes as ct,numpy as np,pandas as pd,subprocess,tempfile,time
from pathlib import Path
save=base/'controls'
def compute(job):
    ph,k,n,L,library,deadline=job
    local=k!=1230
    tag='12' if local or ph==7 else 'start'
    end=1485 if ph==1 and local else 1500
    q=head(ph,tag); orig=base/'replays'/f'p{ph:02d}_{tag}_{n}.npz'
    old=L==20 and not (ph==7 and not local)
    if old:
        z=np.load(orig)
        assert int(z['start'])==k and z['failed'][5]==0
        history=z['states'][:,[0,1,2,5]]
        peak=z['peak'][:,2];smooth=z['smooth'][:,2]
        status='ok'
    else:
        p=initial(q[k]);lib=ct.CDLL(library)
        lib.segment.argtypes=[A,ct.c_double,I,I,I,A,A,J];lib.segment.restype=I
        out=np.empty((1600,7,4));err=np.zeros(1);bad=np.zeros(7,np.int32)
        weight=np.hanning(1600);weight/=weight.sum()
        history=[q[k]];smooth=[];peak=[];status='ok'
        for i in range(k,end):
            if time.monotonic()>=deadline:status='timeout';break
            kick(p,H)
            assert lib.segment(p,H/n,n,max(i,1232),4,out,err,bad)==0
            if bad[5]:status='guard';break
            kick(p,H);history.append(p[[0,1,2,5]])
            v=measures(out[:,[0,1,2,5]])[0][:,0]
            smooth.append(weight@v);peak.append(abs(v).max())
        history=np.array(history)
        np.savez_compressed(save/f'p{ph}_{k}_L{L}_{n}.npz',states=history,smooth=smooth,peak=peak,status=status,failed=bad,err=err)
    assert np.array_equal(q[k],history[0])
    v=measures(np.concatenate([q[:k],history]))[0][:,0]
    t=np.arange(len(v))*H
    raw=event(v,t)[0];t[k+1:]-=.5*H
    hann=event(np.r_[v[:k+1],smooth],t)[0]
    return dict(ph=ph,start=k,L=L,n=n,reused=old,status=status,end=len(v)-1,edge=round(raw/H) if np.isfinite(raw) else np.nan,
                raw=raw,hann=hann,peak=max(peak,default=np.nan)),history[:,:3]
if __name__=='__main__':
    save.mkdir(exist_ok=True);deadline=time.monotonic()+147
    with tempfile.TemporaryDirectory() as root:
        libs={}
        for L in (6,20):
            libs[L]=str(Path(root)/f'L{L}.so')
            src=Path('src/map1.c').read_text().replace('for(int j=9;j>=0;j--',f'for(int j={L//2-1};j>=0;j--')
            subprocess.run(['gcc','-O3','-march=native','-fno-math-errno','-ffp-contract=off','-fPIC','-shared','-Isrc','-x','c','-','-o',libs[L],'-lm'],input=src.encode(),check=True)
        jobs=[(p,k,n,L,libs[L],deadline) for n in (64000,32000) for p,k in [(1,1230),(6,1230),(7,1230),(1,1469),(7,1488)] for L in (6,20)]
        with get_context('fork').Pool(4) as pool:
            runs=pool.map(compute,jobs,chunksize=1)
    a=pd.DataFrame([r[0] for r in runs]).sort_values(['ph','start','L','n'])
    a.to_csv(base/'controls.csv',index=False)
    print(a.to_string(index=False));assert (a.status=='ok').all()
    for x,y in zip(runs[0::2],runs[1::2]):assert np.array_equal(x[1],y[1])
    print('All matched massive trajectories agree exactly.')
