"""Check real WHFast step counts vs the inferred count on a two-body control."""
from pathlib import Path
import os,json,numpy as np,pandas as pd
import sys
rt = "--roundtrip" in sys.argv
suffix = "_rt" if rt else ""
os.chdir(Path(__file__).resolve().parent)
read=lambda f:pd.read_csv(f,float_precision='round_trip')
c=json.loads(Path('../codex/inputs/v1_calibration.json').read_text())
T=c['t_end']; H=T/1500; mu=4*np.pi**2; A=c['a_p_res']; V=(mu/A)**.5
x=pd.read_csv('../../stage-2/neon/data/v1_16phase_initial_states.csv',float_precision='round_trip' if rt else None).query('phase_idx==7')[['p_rel_x','p_rel_y','p_rel_vx','p_rel_vy']].values[0]
def norm(v):return np.sqrt((v*v).sum(axis=-1))
def kep(t,h=1e-20):
    # Codex independent eccentric-anomaly f,g map with complex-step derivatives
    q=x+np.array([1j*h*A,0,0,0])
    r,u=q[:2],q[2:]; r0=norm(r); a=1/(2/r0-u@u/mu)
    nu=np.sqrt(mu/a**3); b=r@u/np.sqrt(mu*a); E=nu*t
    for _ in range(10):
        E-=(E-(1-r0/a)*np.sin(E)+b*(1-np.cos(E))-nu*t)/(1-(1-r0/a)*np.cos(E)+b*np.sin(E))
    f=1-a/r0*(1-np.cos(E));g=(r0/a*np.sin(E)+b*(1-np.cos(E)))/nu
    y=f[:,None]*r+g[:,None]*u
    fd=-np.sqrt(mu*a)*np.sin(E)/r0/norm(y);gd=1-a/norm(y)*(1-np.cos(E))
    w=np.column_stack((y,fd[:,None]*r+gd[:,None]*u))
    return np.log(norm(w.imag/h/[A,A,V,V]))
r=read(f'counted{suffix}.csv')
prev=read('../../stage-5/cross-review/clock.csv')
assert np.array_equal(r.segment,prev.segment) and np.array_equal(r.steps_done,prev.steps)
assert np.array_equal(r.recorded,prev.archived)
print('max log diff vs Stage 5',abs(r.L6-prev.whfast_log).max())
dt=.000125
r['rounded']=np.rint(r.recorded/dt).astype(np.int64)
r['delta_N']=r['rounded']-r.steps_done
r['counted_time']=r.steps_done*dt
r['nominal']=r.segment*H
r['rounded_time']=r['rounded']*dt
for t in ['nominal','recorded','rounded_time','counted_time']:
    ts=r[t].to_numpy()
    r['err_'+t]=r.L6-kep(ts)
    assert np.max(abs(kep(ts)-kep(ts,1e-27)))<1e-9
critical=r[prev.checkpoint].copy()
print(critical[['segment','steps_done','delta_N','err_nominal','err_recorded','err_rounded_time','err_counted_time']].to_string(index=False))
print('max six',critical.filter(like='err_').abs().max().to_dict())
print('max all 250',r.err_counted_time.abs().max(),'off by one',sum(r.delta_N!=0))
res=read('../neon/data/s6_p2_r1_revisit_resets.csv')
res=res[res.tag=='kepler_whfast_dt_2probe']
def val(seg,key):
    return 0 if not seg else float(r.loc[r.segment==seg,key].iloc[0])
for row in res.itertuples():
    a,b=map(int,row.window.split('_'))
    print(row.window,'residuals vs Neon (s6, s30)',*[val(b,k)-val(a,k)-y for k,y in [('L6',row.cl_s6),('L30',row.cl_s30)]])
r.to_csv(f'clock_detail{suffix}.csv',index=False)
critical.to_csv(f'clock_six{suffix}.csv',index=False)
