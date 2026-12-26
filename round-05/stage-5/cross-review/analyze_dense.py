"""Compare the dense follow-up to Neon checkpoints. Units of G are percent of A."""
from pathlib import Path
import os
import numpy as np,pandas as pd
os.chdir(Path(__file__).resolve().parent)
read=lambda f:pd.read_csv(f,float_precision='round_trip')
d=read('dense.csv')
p=read('profiles.csv').query("kicks and pre and solver!='static_ias15'")
out=[]
def first(t,a):
    b=np.flatnonzero(a)
    return t[b[0]] if len(b) else np.nan
for (tag,n,sg),g in d.groupby(['solver','n','sign']):
    t=g.t.to_numpy(); y=g.G_pct.to_numpy()
    assert (np.diff(g.segment.values)==1).all() and ((t+20)<g.cut).all()
    assert np.all(np.diff(t,1)[::2]>10) and np.min(t[2:]-t[:-2])>20
    a=y>=1
    rep=a[:-4]&a[2:-2]&a[4:]
    all5=rep&a[1:-3]&a[3:-1]
    ii=np.flatnonzero(all5)
    longest=max([len(seq) for seq in np.split(a,np.where(np.diff(a))[0]+1) if seq[0]],default=0)
    out.append(dict(solver=tag,n=n,sign=sg,samples=len(g),above=int(a.sum()),longest=longest,first=first(t,a),
        repeated=first(t,rep),five=first(t,all5),last=t[-1],peak=y.max(),peak_t=t[y.argmax()],
        max_min5=np.min(np.lib.stride_tricks.sliding_window_view(y,5),axis=1).max(),
        cut=g.cut.iloc[0]))
summary=pd.DataFrame(out)
summary.to_csv('dense_events.csv',index=False)
print(summary.to_string(index=False,float_format=lambda x:f'{x:.5f}'))
keys=['solver','sign','segment']
pair=d.pivot(index=keys,columns='n',values='G_pct')
assert not pair.isna().any().any()
print('max delta G in percentage points',abs(pair[32000]-pair[64000]).max(),
      'threshold disagreements',sum((pair[32000]>=1)!=(pair[64000]>=1)))
v=d.query("n==64000").merge(p[keys+['G_pct']],on=keys,suffixes=('_codex','_neon'),validate='1:1')
v['abs_diff_pp']=abs(v.G_pct_codex-v.G_pct_neon)
v.to_csv('dense_common.csv',index=False)
print('overlap',v.groupby(['solver','sign']).abs_diff_pp.agg(['size','max']))
print('threshold disagreements',sum((v.G_pct_codex>=1)!=(v.G_pct_neon>=1)))
print(v.sort_values(by='abs_diff_pp').tail(2))
# Extra sensitivity after inspecting how close the last window is to unlock.
rows=[]
for (tag,sg),g in d.query('n==64000').groupby(['solver','sign']):
    for margin in [0,15.5,50,100]:
        b=g[g.t+20+margin<g.cut]
        a=(b.G_pct>=1).values
        u=a[4:]&a[2:-2]&a[:-4]; w=u&a[1:-3]&a[3:-1]
        rows.append(dict(solver=tag,sign=sg,margin_yr=margin,any_count=sum(a),repeat_count=sum(u),five_count=sum(w)))
m=pd.DataFrame(rows)
m.to_csv('margins.csv',index=False)
print('pairs with any / repeated / five hits by margin')
print((m.set_index('margin_yr').filter(like='_count')>0).groupby(level=0).sum())
