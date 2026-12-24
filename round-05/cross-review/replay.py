"""Independent polar RK4 re-integration of I2 using Neon's stored surface.
The alternative reference profiles are exploratory, chosen after opening both reports.
No V1 input or integration. Run from this directory."""
import numpy as np
import pandas as pd
import json
from pathlib import Path
from multiprocessing import Pool

D=Path('inputs/round-05/neon/data')
C=Path('inputs/codex')
meta=json.loads((D/'stageB_meta.json').read_text())
lab='I2_aout4p3_A6_e050'
def table(name):
    return pd.read_csv(D/(name+'.csv')).query('a_out==4.3')
P=table('r4_16phase_manifest').sort_values('phase_idx')
S=table('stageB_2d_precession_surface')
A=table('stageA_pilot_convergence')
R=table('stageB_discriminating_16phase')
pars=pd.read_csv(C/'b3_detuning_audit.csv').query('a_out==4.3').iloc[0]
T=pars.t_end
W=pars.w_lib_ref/2
nk=2*np.pi*np.sqrt(1.03/4.3**3)
g=S[~S.has_outer].pivot(index='a_b',columns='e_free',values='w_4b').sort_index().sort_index(axis=1)
b=g.index.to_numpy()
x=np.r_[0.0,g.columns.to_numpy()**2]
G=np.column_stack((np.zeros(len(b)),g.to_numpy()))
for r in G:
    assert np.isfinite(r[1:11]).all()
    r[0]=r[1]-x[1]*(r[2]-r[1])/(x[2]-x[1])
    i=np.flatnonzero(np.isfinite(r))[-1]
    r[i+1:]=np.maximum(.05*r[1],r[i]+(x[i+1:]-x[i])*(r[i]-r[i-1])/(x[i]-x[i-1]))
# Same six aligned outer-ON comparisons and same drift proxy as in the archive.
deltas=[]
for r in S[S.has_outer].itertuples():
    deltas.append(r.w_4b-g.loc[r.a_b,r.e_free]-.2*W*np.sqrt(1-r.e_free**2))
dw=np.mean(deltas)
f=A[A.variant.isin(['r4_exact','ias15_eps1e9'])].delta_ag_pct.mean()/100
fi=A[A.variant=='ias15_eps1e9'].delta_ag_pct.mean()/100
assert abs(dw-meta['outer_extra_w_i2'])<1.e-12 and abs(f-meta['rg_drifts_pct'][lab]/100)<1.e-12
modes=['M2','M3','drift_only','offset_only','IAS_drift_plus_offset','linear_ref','linear_09870','linear_09667','ext_ref','ext_09870','ext_09667']
drifts=np.repeat([0,f,f,0,fi],16)
offsets=np.repeat([0,dw,0,dw,dw],16)
# Normalize 1D shapes to the same low-e intercept. Preserve fourth-round power law.
profiles=[G[i]*G[4,0]/G[i,0] for i in (4,3,1)]
def run(N,probe=False):
    h=T/N;grid=np.linspace(0,1,2*N+1)
    ab=pars.a_b0_4b_cal*np.exp(grid*T/pars.tau_ab_4b_cal)
    assert ab.min()>b.min() and ab.max()<b.max()
    s=(ab/pars.ab_res_4b_mean)**pars.dlnw_dlnab_4b
    i=np.searchsorted(b,ab)-1
    t=((ab-b[i])/(b[i+1]-b[i]))[:,None]
    slices=G[i]*(1-t)+G[i+1]*t
    if probe:
        repl=pd.read_csv("followup/data/same_grid.csv").query("b==0.099606 and e_target==0.225 and ias==True").iloc[0].g
        slices[:,11]+=(repl-G[4,11])*np.interp(ab,b,np.eye(6)[4])
    def fun(j,y):
        u=np.exp(2*y[0])
        a=y[1]
        rate=np.empty_like(a)
        rate[:80]=np.interp(u[:80],x,slices[j])*(1+drifts*grid[j])**(-3.5)+offsets
        for l,pr in enumerate(profiles):
            where=slice(80+16*l,96+16*l)
            rate[where]=np.interp(u[where],x[:11],pr[:11])*s[j]
            jj=slice(128+16*l,144+16*l)
            rate[jj]=np.interp(u[jj],x[:12],pr[:12])*s[j]
        w=W*np.sqrt(1-u)
        return np.array([w*np.sin(a),2*(rate-nk+w*(.2+np.cos(a)))])
    initial=np.radians(P.theta0_deg.to_numpy())
    y=np.tile(np.array([np.full(16,np.log(pars.e0)),initial]),(1,len(modes)))
    end=[]; peak=y[0].copy()
    for j in range(0,2*N,2):
        k1=fun(j,y)
        k2=fun(j+1,y+h/2*k1)
        k3=fun(j+1,y+h/2*k2)
        k4=fun(j+2,y+h*k3)
        y+=h/6*(k1+2*k2+2*k3+k4)
        peak=np.maximum(peak,y[0])
        if j>=1.6*N:end.append(y[1].copy())
    span=np.ptp(end,axis=0)*180/np.pi
    v=np.diff(np.array(end)[::N//1000],axis=0)
    rev=np.sum(v[:-1]*v[1:]<0,axis=0)
    lock=(span<320)&(rev>0)
    assert np.all(lock|(span>360))
    return pd.DataFrame(dict(steps=N,dt=h,model=np.repeat(modes,16),phase=np.tile(np.arange(16),len(modes)),
                             efin=np.exp(y[0]),peak=np.exp(peak),span_deg=span,reversals=rev,late_lock=lock,invalid_peak=(np.exp(peak)>=.90)))
if __name__=='__main__':
    with Pool(3) as pool: df=pd.concat(pool.map(run,[10000,20000,40000]),ignore_index=True)
    df['late_lock']=df.late_lock.astype('boolean')
    df.loc[df.invalid_peak,['efin','late_lock','span_deg','reversals']]=np.nan
    probe=run(40000,True).iloc[:32].copy()
    probe['difference']=probe.efin.to_numpy()-df[df.steps==40000].efin.to_numpy()[:32]
    probe.to_csv('outputs/replacement.csv',index=False)
    print("0.225 replacement, max change in M2 & M3 final eccentricity",probe.difference.abs().max())
    df.to_csv('outputs/replay.csv',index=False)
    for m,q in df.groupby('model',sort=False):
        for n,rr in q.groupby('steps'):
            ex=R[R.model.str.startswith(m)].sort_values('phase_idx')
            print(m,n,round(rr.efin.mean(),8),'failed',rr.loc[rr.late_lock==False,'phase'].tolist(), 'invalid',int(rr.invalid_peak.sum()),'max delta vs archive',np.max(abs(rr.efin.to_numpy()-ex.e_final.to_numpy())) if len(ex) else '-')
