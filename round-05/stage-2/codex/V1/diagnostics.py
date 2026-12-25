"""After the primary comparison, audit soft cells and sample definitions. No refits."""
import json,sys
import numpy as np, pandas as pd
from pathlib import Path
from direct import rates
sys.path.insert(0,str(Path('archive/round-04/src').resolve()))
from common_r4 import classify_evection_r4,evection_reference_scales
sc=evection_reference_scales(.03,4.,a_b_res=.1)
c=json.loads(Path('models/cal.json').read_text())
grid=pd.read_csv('models/grid.csv',float_precision='round_trip')
grid['weak']=grid.res_e.gt(5e-5)&grid.w_4b.notna()
g=grid.pivot(index='a_b',columns='e_free',values='weak')
b_arr=g.index.to_numpy()
u_arr=np.r_[0.,g.columns.to_numpy()**2]
weak=np.column_stack([np.zeros(len(g),bool),g.to_numpy()])
grid[grid.weak|grid.w_4b.isna()].to_csv('grid_flags.csv',index=False)
angles=np.random.default_rng(2026122455).uniform(0.,360.,(16,4))
assert np.allclose(angles,pd.read_csv('models/phases.csv')[['theta','lambda_out','lambda_b','M_p']],rtol=0,atol=1e-12)
s=pd.read_csv('scored.csv')
assert len(s)==48 and s.end.notna().all() and s[['phase','model']].duplicated().sum()==0
out=[];tracks={};sam=[]
for r in s.itertuples():
    direct=r.model=='M4';i=r.phase
    if direct:
        a=np.load(f'direct/{i:02d}_125.npz')
        b,z,ap=rates(a['q'])
        t=a['t']
        assert str(a['status'])=='finished'
    else:
        a=np.load(f'models/{r.model}_{i:02d}.npz')
        b,z,t=a['ab'],a['z'],a['t']
    be=.1*(b/c['ab_res_4b_mean'])**(.5*c['dlnw_dlnab_4b'])
    key=r.model+'_'+str(i).zfill(2)
    tracks[key]=np.stack([t,abs(z),np.unwrap(np.angle(z**2)),b])
    if r.model=='M2':
        j=np.clip(np.searchsorted(b_arr,b),1,len(b_arr)-1)
        k=np.clip(np.searchsorted(u_arr,abs(z)**2),1,len(u_arr)-1)
        hit=weak[j,k]|weak[j-1,k]|weak[j,k-1]|weak[j-1,k-1]
        sam.append(dict(phase=i,weak_samples=hit.sum(),any_weak=hit.any(),first_weak=t[hit][0] if hit.any() else np.nan))
    for step,window in ([(3,1),(1,1),(3,5)] if direct else [(1,1),(1,5)]):
        q=slice(None,None,step)
        cl=classify_evection_r4(t[q],z[q].real,z[q].imag,be[q],sc,c['t_in'],c['t_res'],smooth_window_pts=window)
        if len(t[q])==501 and window==1:
            assert cl['outcome']==r.label and abs(cl['e_final']-r.end)<1.e-12
        out.append(dict(model=r.model,phase=i,N=len(t[q]),smooth=window,label=cl['outcome'],amp=cl['A_theta_late_deg'],
             span=cl['dtheta_unw_late_deg'],**{'th'+str(int(k)):v for k,v in cl['thresh_locked'].items()}))
a=pd.DataFrame(out);a.to_csv('sensitivity.csv',index=False)
np.savez_compressed('angles.npz',**tracks)
m=pd.DataFrame(sam);m.to_csv('weak_cells.csv',index=False)
print('Worst diagnostics for late windows')
print(a.groupby(['model','N','smooth']).agg({'amp':['min','max'],'span':['min','max'],'th120':'sum','th150':'sum','th160':'sum','th170':'sum'}).to_string())
print('Weak grid visits',m.weak_samples.min(),m.weak_samples.max(),m.any_weak.sum())
print('Paired absolute endpoint ranges')
p=s.pivot(index='phase',columns='model',values='end')
for mod in ['M0','M2']:
    e=abs(p[mod]-p['M4']);print(mod,e.min(),e.median(),e.max())
print('Mean peak by model',s.groupby('model').peak.mean())
print('Contact flags on saved states',s.early_guard.eq(True).sum())
print('Peak sampled',s[s.model=='M4'].peak_dense.max())
print('Largest deviation in time, yr',(s['last']-c['t_end']).abs().max())
