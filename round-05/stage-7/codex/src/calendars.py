"""Explicit check of archived time, recorded fractional drift and step number."""
from maprun import *
import pandas as pd
v=[]
for i in range(16):
    if i==7:continue
    for a in ([32000,64000] if i in [0,15] else [0]):
        q,t=hist(i,a)
        t0=t if a else np.load(f'inputs/{i:02d}_125.npz')['t']
        diff=t0-t
        k=1230
        step=(k*a if a else round(k*T/(1500*.000125)))
        assert max(abs(t-np.arange(1501)*H))<=.00006251
        v.append(dict(phase=i,archive=a,steps=step,ideal=k*H,actual=t[k],recorded=t0[k],
            delta_actual_minus_nominal=t[k]-k*H,delta_recorded_minus_actual=diff[k],
            correction_first_duration=1231*H-t[k],max_recorded_error=max(abs(diff))))
pd.DataFrame(v).to_csv('results/calendar.csv',index=False)
print(pd.DataFrame(v).drop_duplicates('archive').to_string(index=False))
