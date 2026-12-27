"""Score the predeclared strength grid and the restricted-time interaction in each matched four-arm set."""
from core import *
def add(rows,file):rows.extend(score(file))
def mark(kind,d):
    if kind in ('observed','lower') and d>=1500:return 'strong'
    if kind in ('observed','upper') and d<1500:return 'below'
    return 'unresolved'
def joined(g):
    return g.iloc[0] if len(g)==4 and g.nunique()==1 else 'unresolved'
def fixed(x):return np.isfinite(x)
def lim(x,c):return min(x,c) if fixed(x) else c
def calc(files,out):
    rows=[]
    for file in files:add(rows,file)
    a=pd.DataFrame(rows)
    assert not a.duplicated(['phase','n','w10','w11','w12']).any() and max(a.reference)<140
    assert a.dE.max()<1e-8 and a.dL.max()<1e-8
    a.to_csv(out/'events.csv',index=False)
    cases=[];inter=[];adj=[]
    for (ph,n),g in a.groupby(['phase','n']):
        b=g.set_index('slot')
        for mode in ['raw','smooth']:
            correction=(0 if mode=='raw' else .5*H)
            base=b.loc[8];bt=base[mode]
            for j,r in b.iterrows():
                cut=min(base.cut,r.cut)-correction
                kind,years=contrast(bt,r[mode],cut)
                decision=mark(kind,years)
                meta=dict(phase=ph,n=n,mode=mode,slot=j,w11=r.w11,w10=r.w10,w12=r.w12)
                cases.append(dict(**meta,b=bt,t=r[mode],cut=cut,kind=kind,years=years,decision=decision,restricted=lim(r[mode],cut)-lim(bt,cut),complete=(min(base.stop,r.stop)==1500)))
                if 0<j<=8:
                    prev=b.loc[j-1];end=min(prev.cut,r.cut)-correction
                    kind,d=contrast(prev[mode],r[mode],end)
                    adj.append(dict(**meta,lo=prev.w11,hi=r.w11,kind=kind,change=d,
                        reversal=bool(kind in ('lower','observed') and d>=300),
                        opposite=bool(kind in ('upper','observed') and d<=-300)))
            for k,z in [(10,9),(12,12)]:
                for target,other in [(0,z),(4,z+1)]:
                    group=b.loc[[8,target,z+2,other]]
                    for span in [1500,1485]:
                        end=min(group.cut.min(),span*H)-correction
                        B,T0,N0,D0=[lim(x,end) for x in group[mode]]
                        all_obs=(group[mode]<=end).all()
                        orig=T0-B;new=D0-N0
                        inter.append(dict(phase=ph,n=n,mode=mode,neighbor=k,w11=target/8,span=span,end=end,
                            B=B,T=T0,N=N0,D=D0,neighbor_gain=N0-B,alone=orig,conditional=new,I=new-orig,
                            complete=(group.stop>=span).all(),observed=all_obs,censored=int(sum(~(group[mode]<=end)))))
    d=pd.DataFrame(cases);z=pd.DataFrame(inter);x=pd.DataFrame(adj)
    for name,f in [('pairs',d),('interaction',z),('adjacent',x)]:f.to_csv(out/(name+'.csv'),index=False)
    decisions=[];comparisons=[]
    for ph,g in d[d.slot<=8].groupby('phase'):
        cat=g.groupby('slot').decision.apply(joined)
        u=x[x.phase==ph].groupby('slot').reversal.agg(['sum','count'])
        cert=cat.isin(['strong','below']).all() and cat[0]=='strong' and cat[8]=='below'
        single=((cat=='strong').astype(int).diff().dropna()<=0).all()
        qualified=bool(cert and single and u['sum'].max()==0)
        print('phase',ph,','.join(cat.tolist()),'bracket',qualified,'reversal votes',list(u['sum']))
        for j,y in cat.items():
            sub=g[g.slot==j]
            decisions.append(dict(phase=ph,weight=j/8,classification=y,n_strong=(sub.decision=='strong').sum(),
              n_below=(sub.decision=='below').sum(),n_unresolved=(sub.decision=='unresolved').sum(),
              reversal_votes=int(u.loc[j,'sum']) if j else 0,bracket=qualified))
    for (ph,k,w,span),u in z.groupby(['phase','neighbor','w11','span']):
        qualified=len(u)==4 and u.complete.all()
        verdict='reduced' if qualified and u.I.max()<=-300 else ('increased' if qualified and u.I.min()>=300 else 'unresolved')
        comparisons.append(dict(phase=ph,neighbor=k,w11=w,span=span,minimum=u.I.min(),maximum=u.I.max(),
          complete=qualified,all_observed=bool(u.observed.all()),verdict=verdict))
    df=pd.DataFrame(comparisons);df.to_csv(out/'interaction_summary.csv',index=False)
    pd.DataFrame(decisions).to_csv(out/'decisions.csv',index=False)
    print(df[(df.w11==0)&(df.span==1500)].to_string(index=False))
    print('events, stops, max dE dL residual',len(a),sum(a.fail>0),a.dE.max(),a.dL.max(),a.residual.max())
if __name__=='__main__':
    files=sorted(Path('part2').glob('p[169]_*.npz'))
    assert len(files)==6
    calc(files,Path('part2'))
