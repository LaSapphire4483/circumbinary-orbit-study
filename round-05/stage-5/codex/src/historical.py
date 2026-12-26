"""Score the actual original gate on all archived direct probes.
Run on the fixed public Stage 4 tree only. The failed original script was followed
by the N_active fix. These data retain the original scales/intervals."""
import os,hashlib
import numpy as np,pandas as pd
from pathlib import Path
base=Path(os.environ["S4"])
t=base/'neon/data/timeseries'
def verify(path,root):
    for row in path.read_text().splitlines():
        h,k=row.split(maxsplit=1)
        assert hashlib.sha256((root/k).read_bytes()).hexdigest()==h
verify(base/'neon/seal_final.txt',base.parents[1])
for d in ['codex','cross-review']:verify(base/d/'MANIFEST.sha256',base/d)
methods=['whfast_dt','whfast_dt2','ias15']
rows=[]
for tag in methods+['kepler_ias15','kepler_whfast_dt']:
    with np.load(t/f's4_ftle_p7_{tag}.npz') as z:
        for leaf in z.files:
            if not leaf.endswith('_ftle_cum'):continue
            key=leaf.removesuffix('_ftle_cum')
            eps,lag,direction=key.split('_')
            ti=z[key+'_t']; step=z[key+'_ftle_step']; dt=np.diff(np.r_[0.,ti])
            assert abs(ti[-1]-23245.269879)<.001
            assert np.allclose(np.cumsum(step*dt),z[leaf]*ti,atol=1e-9)
            m=(ti>12000)&(ti<=19000)
            rows.append(dict(tag=tag,eps=float(eps[1:]),lag=int(lag[1:]),direction=direction,full=z[leaf][-1],pre=np.average(step[m],weights=dt[m])))
d=pd.DataFrame(rows); assert len(d)==60
d.to_csv('notes/fd60.csv',index=False)
def rel(x):return np.ptp(x)/abs(np.mean(x))
reg=d[~d.tag.isin(methods)][['full','pre']].max()
r=[]
for tag in methods:
    b=d[d.tag==tag]; med=b[['full','pre']].median()
    s=rel(b.groupby('eps').full.median().values)
    f=rel(b.groupby('lag').full.median().values)
    r.append(dict(tag=tag,full=med.full,pre=med.pre,A1=((med>5*reg)&(med>.0001)).any(),scale=s,cadence=f,A2=max(s,f)<.25))
a=pd.DataFrame(r)
print('Direct regular maxima',reg.to_dict())
print(a.to_string(index=False))
print('direct A3',rel(a.full.values),rel(a.full.values[1:]))
v=pd.read_csv(base/'cross-review/reconstructed_rates.csv').query('phase==7').groupby('tag').ftle_full_0_end.median()
for solver in ['ias15','ias15_eps1e11']:
    x=v.loc[methods[:2]+[solver]].values
    print('variational A3',solver,rel(x),rel(x[1:]))
print('raw comparison',pd.read_csv(base/'cross-review/neon_pairing.csv')[['B1','B2','B1_5yr']].sum().to_dict())
