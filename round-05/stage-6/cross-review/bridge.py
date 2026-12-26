"""Rescore archived late replays by the original outer-angle criterion."""
from pathlib import Path
import numpy as np, pandas as pd, os, json
os.chdir(Path(__file__).resolve().parent)
C=Path('../codex')
H=json.loads((C/'inputs/v1_calibration.json').read_text())['t_end']/1500
mu=4*np.pi**2
def angles(q):
    cm=(q[:,0]+q[:,1])/2
    x,y,u,v=(q[:,3]-cm).T
    h=x*v-y*u
    r=np.hypot(x,y)
    w=(v*h/mu-x/r)+1j*(-u*h/mu-y/r)
    ap=1/(2/r-(u*u+v*v)/mu)
    X,Y,U,V=(q[:,2]-cm).T
    m=1.03*mu
    R=np.hypot(X,Y)
    hO=X*V-Y*U
    peri=np.arctan2(-hO*U/m-Y/R,hO*V/m-X/R)
    a=1/(2/R-(U*U+V*V)/m)
    es=(X*U+Y*V)/np.sqrt(m*a)
    lo=peri+np.arctan2(es,1-R/a)-es
    theta=np.unwrap(2*(np.angle(w)-lo))
    return theta,abs(w),ap
def run():
    rows=[]; series=[]
    for f in sorted(Path('replays').glob('*.npz')):
        z=np.load(f)
        seed=str(z['seed']); arm=str(z['arm']); eps=float(z['eps'])
        source=np.load(C/f'inputs/{seed}.npz')['states']
        assert np.array_equal(source[1230,:4],z['states'][0])
        q=np.vstack([source[:1230,:4],z['states']])
        t=np.arange(1501)*H
        assert abs(z['time']-t[1230:]).max()<1e-7
        theta,e,a=angles(q)
        delta=np.degrees(theta-np.median(theta[(t>=6000)&(t<=12000)]))
        hit=(abs(delta)>180)&(t>6000)
        assert not hit[:1231].any()
        ev=t[hit][0] if hit.any() else np.nan
        assert np.isfinite(delta).all()
        l=slice(1230,None)
        valid=(e[l]<.44)&(a[l]<5)&(a[l]>0)
        rows.append((seed,arm,eps,ev,abs(delta[l]).max(),e[-1],e[l].max(),a[l].max(),(~valid).sum(),z['ln'][-1]/(270*H)))
        series.append(pd.DataFrame(dict(seed=seed,arm=arm,rtol=eps,t=t[l],delta_deg=delta[l],e=e[l],a=a[l],stretch=z['ln'])))
    table=pd.DataFrame(rows,columns=['seed','arm','rtol','unlock','max_delta_deg','end_e','max_e','max_a','out_of_domain_samples','rate'])
    print(table.to_string(index=False))
    pd.concat(series).to_csv('bridge_trace.csv',index=False)
    table.to_csv('bridge_summary.csv',index=False)
    if len(table)!=8: print('INCOMPLETE',len(table),'of 8')
    else: assert not table.duplicated(['seed','arm','rtol']).any()
if __name__=='__main__':run()
