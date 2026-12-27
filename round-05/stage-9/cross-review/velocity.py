"""Test physical velocities at the switch and rescore all available non-sham paths."""
from audit import *
from common import vcorr,angle,build,loadlib
build('rk')
lib=loadlib('rk')
weights={'base':[0,0],'no10':[1,0],'half11':[0,.5],'no10_half11':[1,.5],'sham_amp10':[1,0],'sham_amp11h':[0,.5]}
rows=[]
for r in read(N/'p2_velocity_jumps_p9.csv').itertuples():
    p=ref[9][r.start_edge]
    delta=-.5*2.5*r.t_start_yr if r.arm.startswith('sham') else 0.
    u=vcorr(lib,p,weights[r.arm],delta)
    dv=np.linalg.norm(u[3,2:]-p[3,2:])
    dt=np.rad2deg(np.diff(angle(np.array([p,u])))[0])
    dt=(dt+180)%360-180
    eq(dv,r.dv_norm_au_yr,1e-9)
    eq(dt,r.dtheta_osc_deg,1e-7)
    rows.append(dict(start=r.start_edge,arm=r.arm,dv=dv,deg=dt,err_dv=abs(dv-r.dv_norm_au_yr),err_deg=abs(dt-r.dtheta_osc_deg)))
f=pd.DataFrame(rows)
print(f[['err_dv','err_deg']].max())
f.to_csv(here/'switch.csv',index=False)
rows=[]
for r in read(N/'p2_all_runs.csv').itertuples():
    if r.suite=='sham':continue
    a=r.start_edge
    with np.load(N/'p2_states'/(r.tag+'.npz')) as z:
        q=z['states']
    v=[vcorr(lib,p,weights[r.arm] if i or r.mode=='abrupt' else [0,0]) for i,p in enumerate(q)]
    assert all(p is not None for p in v)
    edge,d=outer(np.concatenate([ref[9][:a],np.array(v)]))
    rows.append(dict(start=a,setting=r.rtag,arm=r.arm,mode=r.mode,raw=r.seg_unlock,
                     corrected=edge,by1385=0<=edge<=1385))
x=pd.DataFrame(rows)
assert len(x)==48
x.to_csv(here/'velocity.csv',index=False)
print(x[x.raw!=x.corrected].to_string(index=False))
