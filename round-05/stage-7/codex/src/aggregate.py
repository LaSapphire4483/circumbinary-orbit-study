"""Summarize by phase, leaving a one-sided limit as a bound."""
import pandas as pd,numpy as np
from pathlib import Path
P=Path('results')
p=pd.read_csv(P/'pairs.csv');r=pd.read_csv(P/'events.csv')
tab=[]
for ph,q in p.groupby('phase'):
    a=q[q.member=='ref'].sort_values(['archive','n'])
    ok=a[a.eligible & a.complete]
    expected=4 if ph in [0,15] else 2
    allok=len(ok)==expected
    informative=ok[ok.raw_kind.isin(['observed','lower'])]
    robust=allok and a.strong.all()
    specific=allok and a.specific.all()
    sh=q[q.member!='ref']
    tab.append(dict(phase=ph,tier='primary' if ph in [0,15] else 'extension',repeats=len(a),completed_eligible=len(ok),
       baseline_events=ok.base.count(),half_events=a.loc[a.eligible,'half'].count(),off_events=ok.off.count(),sham_events=a.loc[a.eligible,'sham'].count(),
       lower=ok.raw_kind.eq('lower').sum(),observed=ok.raw_kind.eq('observed').sum(),unknown=ok.raw_kind.eq('unknown').sum(),
       strong_repeats=ok.strong.sum(),specific_repeats=ok.specific.sum(),
       minimum_delay_or_bound=informative.raw_delay.min(),maximum_delay_or_bound=informative.raw_delay.max(),
       minimum_smoothed_or_bound=informative.smooth_delay.min(),min_velocity_or_bound=informative.velocity_delay.min(),
       all_strong=robust,all_specific=specific,shadow_total=len(sh),shadow_complete=sh.complete.sum(),shadow_strong=sh.strong.sum(),
       shadow_off=sh.loc[sh.eligible&sh.complete,'off'].count()))
tab=pd.DataFrame(tab)
tab.to_csv(P/'phase.csv',index=False)
print(tab[['phase','completed_eligible','baseline_events','half_events','off_events','sham_events','strong_repeats','minimum_delay_or_bound','all_strong','all_specific']].round(1).to_string(index=False))
print('eligible arms by group')
r['group']=np.where(r.member!='ref','shadows',np.where(r.archive>0,'main','extra'))
states=r[r.valid].groupby(['group','arm']).agg(total=('complete','size'),completed=('complete','sum'),event=('raw','count'),med_final=('final_e','median'),med_peak=('peak_e','median'),max_peak=('peak_e','max'))
states.to_csv(P/'by_arm.csv')
print(states.to_string())
summary=[]
for tier,q in tab.groupby('tier'):
    print(tier,'phases',len(q),'all_strong',q.all_strong.sum(),'specific',q.all_specific.sum())
for group,t in r[r.valid].groupby('group'):
    idx=['phase','archive','n','member']
    t=t[t.complete]
    for par in ['final_e','final_smooth','peak_e']:
        m=t.pivot(index=idx,columns='arm',values=par)[['direct','off']].dropna()
        summary.append(dict(group=group,metric=par,n=len(m),increased=(m.off>m.direct).sum(),base_median=m.direct.median(),off_median=m.off.median()))
pd.DataFrame(summary).to_csv(P/'e_summary.csv',index=False)
