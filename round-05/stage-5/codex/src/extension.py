"""Apply the preregistered Stage 4 D/G grouping rule on new unreset trajectories."""
import json, os
from pathlib import Path
import numpy as np
import pandas as pd
r=Path('results');s4=Path(os.environ['S4'])
assert json.load(open(r/'decision.json'))['advance']
def event(x,limit):
    over=x>limit
    k=np.flatnonzero(over[:-2]&over[1:-1]&over[2:])
    return int(k[0]) if len(k) else None
events=[];rates=[];groups=[]
for phase in (0,15):
    z=np.load(s4/'neon/data/timeseries'/f's4_varftle_p{phase}_whfast_dt.npz')
    x=np.r_[0.,z['var_d1e0_s6_ex_t']];l=np.r_[0.,z['var_d1e0_s6_ex_cum_log']]
    def rate(t,L,i,j):return (L[j]-L[i])/(t[j]-t[i])
    rates.append(dict(phase=phase,case='Neon_S4_whfast',precursor=rate(x,l,130,204),late=rate(x,l,205,250),full=l[-1]/x[-1]))
    for n in [32000,64000]:
        name=f'p{phase}_{n}'
        data=np.load(r/f'{name}.npz')
        assert str(data['status'])=='finished' and len(data['t'])==1501
        t=data['t'];log=data['logs']
        assert np.all(np.isfinite(log[:,0]))
        L=np.r_[0.,log[:,0].cumsum()]
        rates.append(dict(phase=phase,case=name,precursor=rate(t,L,780,1224),late=rate(t,L,1230,1500),full=L[-1]/t[-1],full32=np.nansum(log[:,1])/t[-1]))
        a=pd.read_csv(r/f'{name}.csv')
        for (window,sign),b in a.groupby(['window','sign']):
            assert np.array_equal(b.segment.values,np.arange(1500))
            g=b.groupby(b.segment//5).median(numeric_only=True).drop(columns='segment')
            groups.append(g.assign(phase=phase,case=name,window=window,sign=sign))
            i=event(g.D.values,.1);j=event(g.G.values,.01)
            def get(k,col):
                return g[col].iloc[k] if k is not None else np.nan
            events.append(dict(phase=phase,case=name,window=window,sign=sign,D_year=get(i,'year'),G_year=get(j,'year'),lag=get(j,'year')-get(i,'year'),G_at_D=get(i,'G'),max_G=g.G.max(),max_D=g.D.max()))
E=pd.DataFrame(events);R=pd.DataFrame(rates)
pd.concat(groups,ignore_index=True).to_csv(r/'ext_groups.csv',index=False)
R.to_csv(r/'ext_rates.csv',index=False);E.to_csv(r/'ext_events.csv',index=False)
print(R.to_string(index=False,float_format=lambda v:f'{v:.7g}'))
print(E.to_string(index=False,float_format=lambda v:f'{v:.7g}'))
