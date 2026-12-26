"""Independent observer using nonsingular mean longitude, accumulated small turns and the physical step calendar."""
import numpy as np,pandas as pd,json
from pathlib import Path
from math import pi
gm=4*pi**2
T=json.loads(Path('inputs/v1_calibration.json').read_text())['t_end']
H=T/1500
def angle(p):
    centre=.5*(p[:,0]+p[:,1])
    x,y,u,v=(p[:,3]-centre).T
    r=np.hypot(x,y); h=x*v-y*u
    phi=np.arctan2(-u*h/gm-y/r,v*h/gm-x/r)
    X,Y,U,V=(p[:,2]-centre).T
    R=np.hypot(X,Y); F=X*V-Y*U; g=1.03*gm
    a=1/(2/R-(U**2+V**2)/g)
    k=V*F/g-X/R;l=-U*F/g-Y/R
    b=1/(1+np.sqrt(1-k*k-l*l));s=(X*U+Y*V)/np.sqrt(g*a)
    lam=np.arctan2(Y/a+l+b*s*k,X/a+k-b*s*l)-s
    return 2*(phi-lam)
def observe(ang,time):
    diff=ang[1:]-ang[:-1]
    d=np.r_[0,np.cumsum(np.arctan2(np.sin(diff),np.cos(diff)))]
    ref=np.median(d[(time>=6000)&(time<=12000)])
    deviation=np.degrees(abs(d-ref))
    onset=next((y for y,a in zip(time,deviation) if y>6000 and a>180),np.nan)
    return onset,np.max(deviation[time>6000]),np.min(abs(deviation[time>6000]-180))
def same(x,y):
    return (np.isnan(x) and np.isnan(y)) or abs(x-y)<1e-7
events=pd.read_csv('results/events.csv',float_precision='round_trip')
pairs=pd.read_csv('results/pairs.csv',float_precision='round_trip')
keys=['phase','archive','n','member']
assert not events.duplicated(keys+['arm']).any()
check=[]
for file in sorted(Path('results').glob('p*.npz')):
    d=np.load(file)
    i,old,n=map(int,[d['phase'],d['archive'],d['n']])
    if old:
        a=np.load(f'inputs/p{i}_{old}.npz')['states'][:1230]
        orig=np.arange(1230)*H
        w=3
    else:
        a=np.load(f'inputs/{i:02d}_125.npz')['q'][:1230,[0,1,3,2]]
        orig=np.rint(np.arange(1230)*H*8000)/8000
        w=1
    matched=events[(events.phase==i)&(events.archive==old)&(events.n==n)]
    assert len(matched)==4*w
    for j in range(4*w):
        a0=['direct','half','off','sham'][j//w]
        sign=['ref','plus','minus'][j%w]
        row=matched[(matched.arm==a0)&(matched.member==sign)].iloc[0]
        k=int(d['last'][j])-1230
        q=np.concatenate((a[:,[0,1,2,3+j%w]],d['states'][:k+1,[0,1,2,3+j]]))
        assert np.isfinite(q).all()
        raw=angle(q);tm=np.r_[orig,d['edge'][:k+1]]
        assert len(tm)==len(raw)
        hit,peak,near=observe(raw,tm)
        m=d['metrics'][:k,j]
        sm=np.r_[raw[:1231],2*np.arctan2(m[:,1],m[:,0])]
        ts=np.r_[tm[:1231],.5*(tm[1230:-1]+tm[1231:])]
        sh,peak_sm,near_sm=observe(sm,ts)
        assert same(hit,row.raw) and same(sh,row.smooth),(file,j,hit,sh,row.raw,row.smooth)
        check.append(dict(phase=i,archive=old,n=n,member=sign,arm=a0,raw=hit,smooth=sh,
            peak_after6k=peak,smooth_peak_after6k=peak_sm,nearest_deg=near,nearest_deg_smooth=near_sm))
out=pd.DataFrame(check);out.to_csv('results/observer.csv',index=False)
print('independent angle scores matched',len(check),'x 2')
print('smallest edge distance from threshold (degrees)',out.nearest_deg.min())
assert len(check)==len(events)
for k,row in pairs.iterrows():
    match=np.isfinite(row.base) and row.base<=row.cut
    alt=np.isfinite(row.off) and row.off<=row.cut
    val=(row.off if alt else row.cut)-(row.base if match else row.cut)
    if row.eligible and (match or alt):assert same(val,row.raw_delay)
    if row.eligible and not (match or alt):assert np.isnan(row.raw_delay)
print('delay bounds checked',len(pairs))
