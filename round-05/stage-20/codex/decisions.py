"""Explicit component votes. Every diagnostic is distinguished from preregistered primary votes."""
from solver import save,np,pd,read as loadcsv
def read(name):return loadcsv(name+'.csv')
rows=[]
def vote(part,j,w,label,values,gate=True,note=''):
    v=list(map(bool,values));result='unresolved' if not gate or not v or not all(x==v[0]for x in v) else ('yes'if v[0]else 'no')
    rows.append(dict(part=part,center=j,window=w,test=label,samples=''.join(str(int(x)) for x in v),result=result,note=note))
x=read('timing');m=read('trough_grids')
for j in [2,3]:
    t=x[(x.center==j)&(x.rate>=32000)]
    r=m[m.center==j].iloc[0]
    # native and 32k must also agree on classification
    ok=len(t)==4 and not t.censored.any() and r.max_vec_rel<=.1 and r.gap<=2 and r.depth<=.01 and t.colrel.max()<=.01
    if j==3:
        vote('T1',j,'trough','lag35to47',(t.lag_min>=35)&(t.lag_max<=47),ok)
        vote('T1',j,'trough','separated',t.separated,ok)
        vote('T2',j,'trough','Qdrop', (t.dL>0)&(t.dQ<0)&(-t.dQ>t.dL),ok)
        vote('T2',j,'trough','lengthAboveHalf',t.Lfrac>.5,ok)
        vote('T2',j,'trough','LaloneDifferent',t.time_L!=t.time,ok)
        vote('T2',j,'trough','QaloneWithin2',t.Qgap_in_32k.abs()<=2+1.e-12,ok)
    else:
        vote('T1',j,'trough','lagUnder2',(t.lag_min>-2)&(t.lag_max<2),ok)
        vote('T1',j,'trough','noSeparation',~t.separated,ok)
        vote('T2',j,'trough','lengthBelowTenth',t.Lfrac<.1,ok)
t=read('geometry');s=read('strength');p=read('dominance')
for w in ['1740','late']:
    for j in range(4):
        g=t[(t.center==j)&(t.window==w)]
        h=s[(s.center==j)&(s.window==w)]
        d=p[(p.center==j)&(p.window==w)].iloc[0]
        stable=all(y.near.nunique()==1 and y.phase.nunique()==1 for _,y in g.groupby('model'))
        ok=h.gate.all()and stable
        if j>=2:
            vote('S1',j,w,'qBetween',h.between,ok)
            vote('S1',j,w,'qLinearWithinQuarter',h.mid_rel<.25,ok and h.dq.abs().min()>=.001)
            vote('S2',j,w,'Pdominates',[d.decision=='P'],d.decision!='unresolved',d.decision)
            vote('S2',j,w,'normalLengthLarger',h.lnB.abs()>h.lnA.abs(),ok)
        vote('S1',j,w,'halfNearIffC128',g[g.model=='Half'].near==(j<2),ok)
        for mod,u in g.groupby('model'):
            vote('S1',j,w,'phase_'+mod,u.phase,u.gate.all())
    a=p[(p.center<2)&(p.window==w)].decision.tolist()
    vote('S2',-1,w,'someC128notP',[any(v not in ('P','unresolved')for v in a)],any(v not in ('P','unresolved')for v in a)or 'unresolved'not in a,'/'.join(a))
v=save('votes',rows)
r=[]
for (part,w,test),g in v.groupby(['part','window','test']):
    vc=g.result.value_counts()
    r.append(dict(part=part,window=w,test=test,yes=vc.get('yes',0),no=vc.get('no',0),unresolved=vc.get('unresolved',0),
        conclusion='refuted' if (g.result=='no').any()else ('supported'if(g.result=='yes').all()else 'unresolved')))
save('verdict',r)
print(v.groupby(['part','result']).size())
print(v[v.result!='yes'].to_string(index=False))
