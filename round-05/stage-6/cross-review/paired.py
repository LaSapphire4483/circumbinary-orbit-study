"""Post-hoc endpoint checks for the bridge only. Do not pool methods."""
from bridge import H
import pandas as pd,numpy as np
r=pd.read_csv('bridge_summary.csv',float_precision='round_trip')
p=pd.read_csv('bridge_trace.csv',float_precision='round_trip')
assert len(r)==8 and len(p)==8*271
keys=['seed','rtol']
u=r.pivot(index=keys,columns='arm',values='unlock')
assert u.base.notna().all()
u['limit']=np.where(u.off.isna(),1500*H,u.off)-u.base
u['censored']=u.off.isna()
print(u)
u.reset_index().to_csv('delays.csv',index=False)
p['k']=(p.t/H).round().astype(int)
starts=1230
kmax=round(r.unlock.min()/H)-1
assert kmax*H < r.unlock.min()
f=p.pivot(index=keys+['k'],columns='arm',values='stretch').reset_index()
f=f[f.k>starts].copy()
for b in ['base','off']:f[b]=f[b]/((f.k-starts)*H)
f['diff']=f.base-f.off
f['ratio']=f.base/f.off
f['t']=f.k*H
f.to_csv('common_endpoints.csv',index=False)
for k in [1344,kmax,1418,1500]:
    s=f[f.k==k]
    print(k,k*H,'base vs off medians',s.base.median(),s.off.median(),'ratio of medians',s.base.median()/s.off.median(),'individual differences',s['diff'].round(7).tolist())
w=f.query('1344 <= k <= @kmax').groupby('k')['diff'].min()
print('all 4 positive windows',sum(w>0),'/',len(w),'min',w.min())
# Are the three massive bodies bitwise identical across interventions with adaptive integration?
mass=[]
for (seed,tol),group in r.groupby(keys):
    a,b=[np.load(f'replays/{seed}_{arm}_{round(-np.log10(tol))}.npz')['states'][:,:3,:2] for arm in ['base','off']]
    xy=np.linalg.norm(a-b,axis=2).max(axis=0)
    r,s=[q[:,1]-q[:,0] for q in [a,b]]
    ang=abs(np.angle((r[:,0]+1j*r[:,1])/(s[:,0]+1j*s[:,1]))).max()
    mass.append([seed,tol,*xy,ang])
print(pd.DataFrame(mass))
pd.DataFrame(mass,columns=['seed','rtol','delta1_au','delta2_au','delta_outer_au','delta_binary_angle_rad']).to_csv('massive.csv',index=False)
