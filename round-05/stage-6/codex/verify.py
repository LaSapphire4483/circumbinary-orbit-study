"""Separate recomputation from positional archives, using scalar osculating eccentricity components."""
from pathlib import Path
import numpy as np,pandas as pd
def check(a,t):
    p=a[:,3:]-a[:,:2].mean(axis=1,keepdims=True)
    x,y,u,v=np.moveaxis(p,-1,0)
    r=np.hypot(x,y);h=x*v-y*u;g=4*np.pi**2
    varpi=np.arctan2(-h*u/g-y/r,h*v/g-x/r)
    X,Y,U,V=(a[:,2]-a[:,:2].mean(axis=1)).T
    R=np.hypot(X,Y);G=g*1.03;H=X*V-Y*U
    per=np.arctan2(-H*U/G-Y/R,H*V/G-X/R)
    aa=1/(2/R-(U*U+V*V)/G);es=(X*U+Y*V)/np.sqrt(G*aa)
    lo=per+np.arctan2(es,1-R/aa)-es
    th=np.unwrap(2*(varpi-lo[:,None]),axis=0)
    center=np.median(th[(t>=6000)&(t<=12000)],axis=0)
    hit=(abs(th-center)>np.pi)&(t[:,None]>6000)
    return np.where(hit.any(axis=0),t[np.argmax(hit,axis=0)],np.nan)
for folder in ['results','extra/completion','extra/cadence']:
    p=Path(folder);ev=pd.read_csv(p/'events.csv')
    for case in p.glob('*.npz'):
        u=np.load(case);name=str(u['source']);n=int(u['n'])
        f=np.load('inputs/'+name+'.npz')
        full=f['states'];prefix=full[:1230]
        q=np.concatenate([prefix[:,:3],np.tile(prefix[:,3:],(1,4,1))],axis=1)
        a=np.concatenate([q,u['states']])
        got=check(a,f['t'][:len(a)])
        want=ev[(ev.seed==name)&(ev.n==n)].raw.to_numpy()
        assert np.allclose(got,want,equal_nan=True,rtol=0,atol=1e-7)
        if n==f['n']:assert np.array_equal(a[:,:6],full[:len(a)])
    counts=pd.read_csv(p/'counts.csv')
    for row in counts.itertuples():
        v=ev[ev.arm==row.arm]
        assert len(v)==12 and (v.raw<=row.year).sum()==row.raw_count and (v.smooth<=row.year).sum()==row.smooth_count
    assert len(ev)==48 and not ev.preexisting.any()
    print(folder,'48 classifications checked',ev.groupby('arm').raw.count().to_dict())
