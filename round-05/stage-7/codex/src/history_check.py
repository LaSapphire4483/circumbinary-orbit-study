"""Post-hoc description of the two available histories and sensitivity to the cutoff."""
from maprun import *
import pandas as pd
from events import contrast
P=Path('results')
records=[]
for ph in [0,15]:
    a,t=hist(ph,32000);b,u=hist(ph,64000)
    assert np.array_equal(a[0],b[0])
    for s in [0,390,780,1224,1230]:
        r=a[s]-b[s]
        p=a[s,3]-.5*(a[s,0]+a[s,1]);q=b[s,3]-.5*(b[s,0]+b[s,1])
        d=p-q
        def az(state):
            r=state[1]-state[0];return np.arctan2(r[1],r[0])
        gap=np.angle(np.exp(1j*(az(a[s])-az(b[s]))))
        records.append(dict(phase=ph,edge=s,year=t[s],planet_distance=np.linalg.norm(d[:2]),
          planet_velocity_gap=np.linalg.norm(d[2:]),outer_distance=np.linalg.norm(r[2,:2]),binary_angle_rad=gap,
          e1=abs(orb(p)[0]),e2=abs(orb(q)[0])))
df=pd.DataFrame(records)
df.to_csv(P/'history_gaps.csv',index=False)
print(df[df.edge==1230].to_string(index=False))
q=pd.read_csv(P/'pairs.csv',float_precision='round_trip').query("member=='ref' and eligible and complete")
results=[]
for j in [1418,1450,1475,1500]:
    c=j*H
    for k,a in q.groupby(q.archive>0):
        obs=[contrast(t.base,t.off,c) for t in a.itertuples()]
        results.append(dict(tier='primary' if k else 'extension',edge=j,year=c,n=len(obs),lower=sum(mode=='lower' for mode,x in obs),
             both_censored=sum(mode=='unknown' for mode,x in obs),observed=sum(mode=='observed' for mode,x in obs),
             strong_raw=sum(mode in ('observed','lower') and x>1500 for mode,x in obs)))
s=pd.DataFrame(results)
print(s.to_string(index=False))
s.to_csv(P/'cutoff.csv',index=False)
