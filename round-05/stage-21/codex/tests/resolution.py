"""Supplementary event coverage and step-sensitivity diagnostics. No crossing inferred between samples."""
from run import *
import analyze as a
from itertools import groupby
a.jobs={r.run:r for r in read('runs.csv').itertuples()}
e=[];diag=[];domains=[]
for (key,arm),group in groupby(sorted(tasks,key=lambda row:(row['id'],row['arm'],int(row['n']))),key=lambda row:(row['id'],row['arm'])):
    s,t=map(a.load,list(group))
    stop=min(len(s),len(t));x=t[:stop];y=s[:stop]
    tag=dict(id=key,arm=arm,stop96=1720+(len(s)-1)/256,stop128=1720+(len(t)-1)/256,common=1720+(stop-1)/256)
    def ratio(i,j):
        return norm((i-j).reshape(stop,-1))/np.maximum(norm(i.reshape(stop,-1)),1e-300)
    d=ratio(x[:,5]/units,y[:,5]/units)
    state=norm((x[:,0]-y[:,0])/units)
    m=ratio(x[:,1:5]/units,y[:,1:5]/units)
    item=dict(**tag,peak_d_rel=max(d),peak_M_rel=max(m),peak_state_abs=max(state),last_d_rel=d[-1],last_state_abs=state[-1])
    for z,label,value in [(d,'d001',1e-2),(d,'d01',.1),(state,'state1e6',1e-6),(state,'state01',.1)]:
        mask=z>value
        chang=np.diff(np.r_[False,mask,False].astype(int));at=np.flatnonzero(chang==1);bye=np.flatnonzero(chang==-1)
        item[label]=1720+at[0]/256 if len(at)else np.nan
        for l,r in zip(at,bye):e.append(dict(**tag,label=label,first=1720+l/256,last=1720+(r-1)/256,return_at=1720+r/256 if r<stop else np.nan,count=r-l,right_censored=r==stop))
    diag.append(item)
    for obs,sl in a.W.items():
        if obs not in ['late','full','1740','1730']:continue
        if sl.stop>stop:
            domains.append(dict(**tag,window=obs,status='censored'));continue
        x1=x[sl,5]/units;y1=y[sl,5]/units
        dx=a.frac(y1,x1)
        domains.append(dict(**tag,window=obs,status='D_grid_failure'if dx>.1 else 'D_grid_pass',abs_D=a.rms(y1-x1),rel_D=dx,abs_state=a.rms((x[sl,0]-y[sl,0])/units)))
r=save('tests/resolution',diag);u=save('tests/domains',domains)
if e:save('tests/episodes',e)
print(u.groupby(['window','status']).size())
print(r.nlargest(6,'peak_d_rel').to_string(index=False))
