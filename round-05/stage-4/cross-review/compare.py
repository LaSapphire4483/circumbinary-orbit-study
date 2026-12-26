"""Measure both teams' position and shape events with the locked Codex rule."""
import numpy as np,pandas as pd,os
from pathlib import Path
c=Path(os.environ['CODEX'])/'results'
cols=['case','sign','window','segment','year','D','G']
ng=pd.read_csv('replay_segments.csv')
print('max endpoint discrepancies in AU')
ng['error']=ng[['ref_endpoint_err','shadow_endpoint_err']].max(axis=1)
print(ng[ng.window=='full'].groupby(['case','sign']).error.agg(['median','max',lambda s:(s>.0003).sum()]).to_string())
cg=[]
for name in ['coarse','fine','kepler','static']:
    df=pd.read_csv(c/f'{name}.csv')
    cg.append(df.loc[df.n==1600,cols].assign(error=0.,case='codex_'+name))
both=pd.concat([ng[cols+['error']],*cg],ignore_index=True)
events=[];series=[]
def first(cond):
    w=np.flatnonzero(cond[:-2]&cond[1:-1]&cond[2:])
    return w[0] if len(w) else None
for (tag,sign,window),a in both.groupby(['case','sign','window']):
    assert np.array_equal(a.segment,np.arange(1500))
    y=a.year.values.reshape(-1,5)[:,2]
    for mask in ['all','exclude']:
        ok=(a.error<=.0003) if mask=='exclude' else a.error>=0
        b=a[['D','G']].where(ok).groupby(a.segment//5)
        v=b.median().where(b.count()>=3)
        if mask=='all':
            series.append(v.assign(case=tag,sign=sign,window=window,year=y))
        d=v.D.values;g=v.G.values
        i=first(d>.1)
        def get(x,i):return np.nan if i is None else x[i]
        for limit in [.005,.01,.02]:
            j=first(g>limit)
            events.append(dict(case=tag,sign=sign,window=window,mask=mask,G_limit=limit,D_year=get(y,i),G_year=get(y,j),lag=get(y,j)-get(y,i),G_at_D=get(g,i),peak_G=np.nanmax(g),missing_groups=np.isnan(g).sum()))
E=pd.DataFrame(events)
E.to_csv('paired_events.csv',index=False)
pd.concat(series,ignore_index=True).to_csv('paired_series.csv',index=False)
main=E.query("window=='full' and mask=='all' and G_limit==0.01").copy()
old=pd.read_csv(c/'events.csv')
for row in main[main['case'].str.startswith('codex_')].itertuples():
    ref=old[(old['case']==row.case[6:])&(old.sign==row.sign)&(old.window=='full')&(old.n==1600)].iloc[0]
    assert np.allclose([row.D_year,row.G_year,row.G_at_D],[ref.D_year,ref.G_year,ref.G_at_D],equal_nan=True)
print('primary')
print(main.to_string(index=False,float_format=lambda v:f'{v:.7g}'))
print('sensitivity check')
print(E.groupby(['window','mask','G_limit']).lag.agg(['min','max','count']).to_string())
print(E[E.G_limit==.01].groupby(['case','sign']).G_year.agg(['min','max']).to_string())
