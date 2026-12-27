"""Summarize local diagnostics, report bounds, and test cross-team statements."""
from pathlib import Path
import numpy as np
import pandas as pd

here=Path(__file__).resolve().parent
def read(f):return pd.read_csv(here/f,float_precision='round_trip')
t=read('timing.csv')
raw=t.query('clock=="raw"')
assert len(raw)==16 and len(t)==48
for s,step,ramp in [(1230,1336,None),(1300,1377,1390),(1360,1420,1416),(1381,1389,1431)]:
    v=t[t.start==s]
    assert len(v)==12 and set(v.N)=={step}
    if ramp:assert set(v.Nr)=={ramp}
    assert ((v.abrupt_yr<0)==(s<1360)).all()
assert (t[t.start==1300].ramp_yr>0).all()
i=read('interaction.csv').query('mode=="step"')
assert i.kind.value_counts().to_dict()=={'lower':8,'observed':8}
assert (i.I_restricted_yr>0).all()
v=read('velocity.csv')
assert len(v[v.raw!=v.corrected])==3
e=read('edges.csv')
assert (e[e.valid<1500].raw>=0).all()
print('Guards after first crossings',e[e.valid<1500].groupby('team').size().to_dict())
print('Velocity shifts on nonsham Neon runs')
print(v[v.raw!=v.corrected].to_string(index=False))

d=read('../neon/data/p1_last4_branches.csv')
for col in ['outer_end_deg','turns_11']:
    x=d.groupby(['phase','arm'])[col].agg(lambda v:v.max()-v.min())
    print('Neon within-configuration spread',col,x.idxmax(),x.max())
m=read('../neon/data/p2_overlap_audit.csv')
for k in ('S1011_trunc_res_max','S1112_trunc_res_max'):
    print(k,m.loc[m[k].idxmax(),'label'],m[k].max())
w=read('../codex/part2/width.csv')
assert w[w.window.isin(['before','cross','no_loss'])].simultaneous.sum()==0
assert w[w.window=='after'].simultaneous.sum()==2
print('Codex 1360 gradual removal to 1416')
print(w[(w.start==1360)&(w.arm=='Nr')&(w.window.isin(['before','cross']))].groupby(['n','pair']).max_retained.max())
a=read('local.csv').assign(start=1230)
b=read('later.csv')
assert len(a)==1080 and len(b)==784
all_runs=pd.concat([a,b])
result=[]
for (s,c,n),g in all_runs.groupby(['start','setting','n']):
    edge=e[(e.start==s)&(e.setting==c)&(e.arm=='Nr')].iloc[0]
    for stop in sorted({edge.raw,edge.triple}):
        part=g[g.end<=stop]
        assert np.array_equal(part.end,np.arange(s+1,stop+1))
        assert part.S10.notna().sum()==1
        result.append(dict(start=s,setting=c,n=n,through=stop,
                       peak10_11=part.S10.max(),peak11_12=part.S12.max(),
                       joint=int(part.joint10.sum()+part.joint12.sum()),
                       peak12_at=part.loc[part.S12.idxmax(),'end'],dx_AU=part.planet_dx_AU.max(),
                       delta_p=part.max_dp_AUyr.max()))
r=pd.DataFrame(result)
r.to_csv(here/'bridges.csv',index=False)
print(r.to_string(index=False))
assert (r.joint==0).all() and (r[r.start==1360][['peak10_11','peak11_12']]<.76).all().all()
cad=read('cadence.csv').query('arm=="B" and stride==128').set_index('pair')
assert int(cad.loc['11-12','offsets_above'])==99
print('Passed')
