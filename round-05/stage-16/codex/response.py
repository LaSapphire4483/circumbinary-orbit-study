"""Predeclared finite symmetric perturbation check, kept separate from the crossed matrix."""
from perturb import *
from observe import bits,tab
from contrast import table
def measure():
    rows=[];planes=[];outputs=[]
    for arm in 'YD':
        for n in G:
            with load('data/%s_C128_%d.npz'%(arm,n)) as native:center=native['state']
            for power in [8,7]:
                with load(base/f'pair_{arm}_{n}_{power}.npz') as f:
                    assert (str(f['arm']),int(f['n']),int(f['power']))==(arm,n,power)
                    raw=f['edges'];score=f['stats'];legs=len(raw)-1
                    assert raw.shape==(legs+1,4,4) and np.isfinite(raw).all()
                    assert bits(raw[0],initial(arm,power))
                    assert list(f['back'])==[hashes[1500+i]for i in range(len(score))]
                    assert (score[:legs,:,0]==n).all() and not score[:legs,:,1].any()
                    outputs.append(dict(arm=arm,n=n,power=power,cut=1500+legs,steps=4*legs*n,timeout=bool(f['timeout']),
                             guard=int((score[:,:,1]!=0).sum()),e_peak=score[:legs,:,2].max(initial=0.)))
                for j,direction in enumerate(('position','momentum')):
                    length=min(len(center),legs+1)
                    p=raw[:length,2*j].astype(np.longdouble);m=raw[:length,2*j+1].astype(np.longdouble)
                    dx=((p-m)/2)/units;c0=((p+m)/2-center[:length])/units
                    h=np.sqrt((dx**2).sum(axis=1))
                    dc=np.sqrt((c0**2).sum(axis=1))
                    assert abs(h[0]*10**power-1)<1e-6 and (h>0).all()
                    for k in range(length):
                        rows.append(dict(arm=arm,n=n,power=power,direction=direction,t=1500+k,half=float(h[k]),
                          gain=float(h[k]/h[0]),midratio=float(dc[k]/h[k]),dr=float(np.linalg.norm(dx[k,:2])),dp=float(np.linalg.norm(dx[k,2:]))))
    tab('pair_runs',outputs);t=tab('response',rows)
    for (direction,i),w in t.groupby(['direction','t']):
        y=w[w.arm=='Y'].set_index(['n','power']);d=w[w.arm=='D'].set_index(['n','power'])
        if len(y)!=4 or len(d)!=4:continue
        ratio=y.gain/d.gain;yr=y.gain.max()/y.gain.min();dr=d.gain.max()/d.gain.min()
        valid=max(yr,dr)<=1.1 and w.midratio.max()<=.1
        sign=('Y>D' if ratio.min()>1 else 'D>Y' if ratio.max()<1 else 'mixed')
        planes.append(dict(direction=direction,t=i,Y_min=y.gain.min(),Y_max=y.gain.max(),D_min=d.gain.min(),D_max=d.gain.max(),
           min_ratio=ratio.min(),max_ratio=ratio.max(),Y_range=yr,D_range=dr,worst_mid=w.midratio.max(),within_scale=valid,order=sign,
           disjoint=bool(y.gain.min()>d.gain.max() or d.gain.min()>y.gain.max())))
    v=tab('envelopes',planes)
    print('paired batches',len(outputs),'rows',len(t),'matched times',len(v))
if __name__=='__main__':measure()
