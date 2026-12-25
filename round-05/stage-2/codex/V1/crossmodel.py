"""Supplementary reproducibility test only. Compare polar prediction with the frozen Stage B XY implementation."""
import numpy as np,pandas as pd,json,sys,time
from pathlib import Path
from scipy.interpolate import PchipInterpolator
sys.path.insert(0,str(Path('archive/round-05/neon/src').resolve()))
import run_stageC_validation as ref
start=time.time()
d=Path('models')
c=pd.Series(json.loads((d/'cal.json').read_text()))
g=pd.read_csv(d/'grid.csv',float_precision='round_trip')
sub=g[np.isclose(g.a_b,c.ab_res_4b_mean)&g.w_4b.notna()&(g.e_free<=.201)].sort_values('e_free')
ee=sub.e_free.to_numpy()**2
w=sub.w_4b.to_numpy()
p=PchipInterpolator(np.r_[0.,ee],np.r_[np.polyfit(ee[:3],w[:3],1)[1],w])
tab,b,u=ref.make_2d_interpolator(g,c.system_label)
missing=np.column_stack([np.zeros(len(b),bool),g.pivot(index='a_b',columns='e_free',values='w_4b').isna().to_numpy()])
sc=ref.evection_reference_scales(.03,4.,a_b_res=.1)
ph=pd.read_csv(d/'phases.csv',float_precision='round_trip').set_index('phase')
rows=[]
for row in pd.read_csv(d/'predictions.csv',float_precision='round_trip').itertuples():
    i=row.phase
    name={'M0':'M0_emp1D_r4','M2':'M2_emp2D_nonsep'}[row.model]
    t0=time.time()
    s=ref.integrate_model_ode(name,c.system_label,4.,c,ph.loc[i,'theta'],p,ee[-1],p,ee[-1],tab,(b[0],b[-1]),u[-1],n_out=500)
    assert abs(s['t_yr'][-1]-c.t_end)<.0001
    cl=ref.classify_evection_r4(s['t_yr'],s['X'],s['Y'],s['a_b_eff'],sc,c.t_in,c.t_res,disrupted_flag=s['disrupted'])
    o=np.load(d/f'{row.model}_{i:02d}.npz')
    x=abs(o['z'])**2
    j=np.clip(np.searchsorted(b,o['ab']),1,len(b)-1)
    k=np.clip(np.searchsorted(u,x),1,len(u)-1)
    hit=missing[j,k]|missing[j-1,k]|missing[j,k-1]|missing[j-1,k-1]
    rows.append(dict(model=row.model,phase=i,xy_label=cl['outcome'],same=cl['outcome']==row.label,xy_end=s['e'][-1],
        abs_end_diff=abs(s['e'][-1]-row.end),max_path_diff=np.max(abs(s['e']-abs(o['z']))),
        cap_samples=int((x>(ee[-1] if row.model=='M0' else u[-1])).sum()),
        missing_cell_samples=int(hit.sum()) if row.model=='M2' else None,
        sec=time.time()-t0))
a=pd.DataFrame(rows)
a.to_csv('crossmodel.csv',index=False)
print(a.groupby('model').agg({'same':'sum','abs_end_diff':'max','max_path_diff':'max','cap_samples':['min','max'],'missing_cell_samples':['min','max']}).to_string())
print('Wall time',time.time()-start)
