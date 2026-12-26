import os,sys
from pathlib import Path
base=Path(__file__).resolve().parent
os.chdir(base.parent/'codex')
sys.path.insert(0,'src')
from maprun import *
from events import event
import pandas as pd
D=base.parent/'neon/data/p2_states'
save=base/'replays'
def head(ph,tag):
    if ph==7:
        return np.concatenate([np.load(base/'starts/coarse.npz')['states'][:1230,:4],
                    np.load(base/'starts/coarse_off_12.npz')['states']])
    x=np.load(D/f'pre1230_own_p{ph:02d}.npz')['states']
    if tag=='start':return x
    y=np.load(D/f'late_own_p{ph:02d}_w0_tol{tag}.npz')['states']
    assert np.array_equal(x[-1],y[0])
    return np.concatenate([x[:-1],y])
def trial(args):
    ph,tag,n,deadline,lead=args; then=time.monotonic()
    target={1:1481,6:1463,7:1492}[ph]
    name=f'h{lead}_p{ph:02d}_{tag}_{n}'
    local=tag!='start'
    k=target-lead
    end=(1500 if ph==7 else target+4) if local else 1500
    q=head(ph,tag);p=initial(q[k]);lib=setup(1)
    out=np.empty((1600,7,4));err=np.zeros(1);bad=np.zeros(7,np.int32)
    weight=np.hanning(1600);weight/=weight.sum()
    past=measures(q[:k])[0][:,0]
    history=[p.copy()];smooth=[];peak=[];status='ok'
    for i in range(k,end):
        if time.monotonic()>=deadline:status='timeout';break
        kick(p,H)
        # i appears only in the switch weight. From 1232 upward weight is 1.
        assert lib.segment(p,H/n,n,max(1232,i),4,out,err,bad)==0
        if bad[5]:status='off_guard';break
        kick(p,H);history.append(p.copy())
        w,a=measures(out);smooth.append(weight@w);peak.append(abs(w).max(axis=0))
    h=np.array(history);z=measures(h)[0]
    np.savez_compressed(save/(name+'.npz'),start=k,states=h,smooth=smooth,peak=peak,failed=bad,err=err,ph=ph,tag=tag,n=n,status=status)
    rows=[]
    for j in ([2] if local else [0,2]):
        v=np.r_[past,z[:,j]];ts=np.arange(len(v))*H
        raw,_,_=event(v,ts)
        sm=np.r_[v[:k+1],np.array(smooth)[:,j]]
        tt=ts.copy();tt[k+1:]-=H*.5
        hann=event(sm,tt)[0]
        a=np.unwrap(np.angle(v*v))
        a=np.degrees(a-np.median(a[(ts>6000)&(ts<=12000)]))
        sense=np.sign(a[round(raw/H)]) if np.isfinite(raw) else 0
        rows.append(dict(phase=ph,start=k,tag=tag,n=n,arm='off' if j else 'base',end=len(v)-1,status=status,raw=raw,hann=hann,sign=sense,
                       post_max_deg=max(abs(a[k:])),peak_e=np.max(np.array(peak)[:,j]),guard=bad[j+3],seconds=time.monotonic()-then))
    print(name,[(v['status'],round(v['raw'],1),round(v['hann'],1)) for v in rows],flush=True)
    return rows

if __name__=='__main__':
    deadline=time.monotonic()+87
    jobs=[(6,'13',n,deadline,lead) for lead in [10,8,6,4,2,1] for n in [32000,64000]]
    with get_context('fork').Pool(4) as pool:
        a=sum(pool.map(trial,jobs,chunksize=1),[]);pd.DataFrame(a).to_csv(base/'horizon.csv',index=False)
