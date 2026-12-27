"""Compare the time development of the two sensitive protocols at stored edges."""
from audit import *
x=pd.read_csv('audit.csv',dtype={'setting':str})
for r in x[(x.team=='Neon')&(x.setting=='rk8_64k')].itertuples():
    with np.load(r.source) as arc:assert int(arc['n_accept'])==12800000
print('All 16 Neon fixed-step runs from 1300 report 12,800,000 accepted steps.')
rows=[]
history=archive(9)[:1300]
for arm in ('ramp25','w10'):
    group=x[x.arm==arm]
    fixed=group[(group.team=='Neon')&(group.setting=='rk8_64k')].iloc[0]
    def loadq(path):
        q=np.load(path)['states']
        d=outer(np.vstack([history,q]))[1][1300:]
        return q,d
    q0,d0=loadq(fixed.source)
    for row in group.itertuples():
        q,d=loadq(row.source)
        u=abs(d-d0)
        f=lambda threshold:1300+int(np.where(u>threshold)[0][0]) if (u>threshold).any() else -1
        dx=np.linalg.norm(q[:,3,:2]-q0[:,3,:2],axis=1)
        rows.append(dict(arm=arm,team=row.team,setting=row.setting,raw=row.raw,reference=fixed.setting,ref_event=fixed.raw,final_edge=row.stop,
                         abs_max_own_deg=max(abs(d)),max_before_1304_deg=max(u[:4]),first_over_1deg=f(1),
                         first_over_10deg=f(10),first_over_90deg=f(90),dx1301_AU=dx[1],outer_at_ref_cross_deg=d[fixed.raw-1300]))
    print(arm,[(z['setting'],z['first_over_1deg'],z['first_over_90deg'])for z in rows if z['arm']==arm])
pd.DataFrame(rows).to_csv('disputed_paths.csv',index=False)
