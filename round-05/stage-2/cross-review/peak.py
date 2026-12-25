"""Post-exchange sensitivity of the M2 solution to a single knot. Not a refit."""
import numpy as np,pandas as pd,json,sys,os
from pathlib import Path
from scipy.interpolate import PchipInterpolator
base=Path(os.getenv('CODEX','../private-stage2'))/'V1'
sys.path.insert(0,str((base/'archive/round-05/neon/src').resolve()))
import run_stageC_validation as ref
d=base/'models'
c=pd.Series(json.loads((d/'cal.json').read_text()))
g=pd.read_csv(d/'grid.csv',float_precision='round_trip')
sc=ref.evection_reference_scales(.03,4.,a_b_res=.1)
ph=pd.read_csv(d/'phases.csv',float_precision='round_trip').set_index('phase')
b0=np.sort(g.a_b.unique())[1]; idx=g.a_b.eq(b0)&g.e_free.eq(.225)
assert idx.sum()==1 and abs(b0-.09693725)<1e-7
row=g[g.a_b==b0].set_index('e_free').w_4b
col=g[g.e_free==.225].sort_values('a_b')
print(col[['a_b','w_4b']])
# Interpolate within the row in e^2, or between the neighboring binary separations.
values={'original':row[.225],'interp_e2':np.interp(.225**2,[.2**2,.25**2],[row[.2],row[.25]]),
        'interp_b':np.interp(b0,col.a_b.iloc[[0,2]],col.w_4b.iloc[[0,2]]),
        'flat_020':row[.2]}
records=[]
for name,val in values.items():
    h=g.copy();h.loc[idx,'w_4b']=val
    tab,b,u=ref.make_2d_interpolator(h,c.system_label)
    assert np.isfinite(tab.values).all()
    for i,q in ph.iterrows():
        s=ref.integrate_model_ode('M2_emp2D_nonsep',c.system_label,4.,c,q.theta,None,0,None,0,tab,(b[0],b[-1]),u[-1],n_out=500)
        assert abs(s['t_yr'][-1]-c.t_end)<1e-6
        cl=ref.classify_evection_r4(s['t_yr'],s['X'],s['Y'],s['a_b_eff'],sc,c.t_in,c.t_res,disrupted_flag=s['disrupted'])
        records.append(dict(replacement=name,g=val,phase=i,label=cl['outcome'],lock=cl['sustained_capture'],end=s['e'][-1],peak=s['e'].max()))
    a=pd.DataFrame(records);a.to_csv('peak.csv',index=False)
    print(a.groupby('replacement').agg({'g':'first','lock':'sum','end':'mean','peak':'max'}),flush=True)
