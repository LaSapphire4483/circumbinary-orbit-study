"""Post-registration check from raw states only. No imports from the integration code."""
import json
from pathlib import Path
import numpy as np
import pandas as pd

G = 4*np.pi**2
H = json.loads(Path("inputs/v1_calibration.json").read_text())['t_end']/1500
def elements(q,mu):
    r,v=q[:,:2],q[:,2:]
    radius=np.linalg.norm(r,axis=1)
    v2=(v*v).sum(axis=1)
    dot=(v*r).sum(axis=1)
    a=1/(2/radius-v2/mu)
    evec=((v2-mu/radius)[:,None]*r-dot[:,None]*v)/mu
    peri=np.arctan2(evec[:,1],evec[:,0])
    assert np.all(a>0)
    ecc=np.linalg.norm(evec,axis=1)
    if mu==G:
        assert np.min(ecc)>1e-10
    esin=dot/np.sqrt(mu*a)
    ecc_anomaly=np.arctan2(esin,1-radius/a)
    # Near circularity use true longitude minus the equation of center.
    # Its first order term is 2 e sin(E) and the neglected term is O(e^2).
    fallback=np.arctan2(r[:,1],r[:,0])-2*esin
    return peri,np.where(ecc<1.e-8,fallback,peri+ecc_anomaly-esin)

def deviations(arr):
    center=arr[:,:2].mean(axis=1)
    peri=elements(arr[:,3]-center,G)[0]
    lam=elements(arr[:,2]-center,1.03*G)[1]
    t=np.arange(len(arr))*H
    x=np.rad2deg(np.unwrap(2*(peri-lam)))
    return x-np.median(x[(t>=6000)&(t<=12000)])

def first(x):
    return int(np.flatnonzero((np.abs(x)>180)&(np.arange(len(x))*H>=6000))[0])

def run():
    a=np.load('inputs/pre1230_own_p09.npz')['states']
    b=np.load('inputs/p2_p09_L20_w11_1000_tol13.npz')['states']
    assert np.array_equal(a[-1],b[0])
    history=np.vstack((a[:-1],b))
    origin=first(deviations(history))
    table=pd.read_csv("part2/events.csv").set_index(['key','n'])
    segments=pd.read_csv("part2/segments.csv.gz")
    rows=[]
    files=list(Path('part1').glob('*.npz'))+list(Path('part2').glob('*.npz'))
    assert len(files)==len(table)==14
    for file in sorted(files):
        with np.load(file) as f:
            arm,n,state=str(f['name']),int(f['n']),f['states']
            key='base' if arm=='base' else ('q' if arm=='quarter' else 'h')+('cos' if file.parent.name=='part1' else file.stem.split('_')[0])
            assert np.array_equal(state[0],history[1300])
            assert state.shape==(201,4,4) and f['dense'].shape==(200,64,4,4)
            assert np.array_equal(f['dense'][0],f['fine'][50::50])
            d=deviations(np.vstack((history[:1300],state)))
            edge=first(d)
            rec=table.loc[(key,n)]
            raw=segments[(segments.key==key)&(segments.n==n)].sort_values('end')
            err=np.abs(raw.angle.to_numpy()-d[1301:]).max()
            assert err<1.e-8 and d[edge]<-180 and np.all(d[edge:]<-180)
            assert all(rec[k]==edge for k in ('raw','med','velocity','persist')) and rec.returns==0
            assert rec.status=='ok' and rec.stop==1500 and rec.bad==0
            rows.append(dict(key=key,n=n,edge=edge,previous_deg=d[edge-1],first_deg=d[edge],max_error_deg=err))
    result=pd.DataFrame(rows).sort_values(['n','key'])
    grid=result.pivot(index='key',columns='n',values='edge')
    assert grid.shape==(7,2) and (grid[48000]==grid[96000]).all()
    contrasts=pd.read_csv('part2/contrasts.csv')
    assert len(contrasts)==120 and set(contrasts.status)=={'observed'}
    for row in contrasts.itertuples():
        diff=grid.loc[row.left,row.n]-grid.loc[row.right,row.n]
        assert row.edges==diff and abs(row.years-diff*H)<1.e-10
    directions=pd.read_csv('part2/directions.csv')
    for row in directions.itertuples():
        diff=grid.loc[row.left]-grid.loc[row.right]
        expected=int((diff>1).all())-int((diff< -1).all())
        assert row.robust_sign==expected and row.censored==0
    assert len(directions)==6 and directions.robust_sign.abs().sum()==4
    result.to_csv('records/angle_audit.csv',index=False)
    print('Original archived history edge',origin)
    print('Fresh restarts checked',len(rows),'contrasts',len(contrasts),'directions',len(directions))
    print('Maximum disagreement in degrees',result.max_error_deg.max())
    print('Minimum distance to threshold at either bracketing edge, deg',min(180+result.previous_deg.min(),-180-result.first_deg.max()))
if __name__=='__main__':
    run()
