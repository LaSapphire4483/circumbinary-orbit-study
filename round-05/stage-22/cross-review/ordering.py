"""Post-seal sign between ordered roots, determined by change in size of M n."""
from compare import *
def main():
    out=[];h=[];margin=[]
    for team in 'CN':
        obs=common(team,'observations').set_index(['id','window','mode','n','remove'])
        roots=common(team,'boundaries')
        for r in roots[(roots.metric=='gain')&roots.window.isin(pw+sw)].itertuples():
            a=[]
            for n in [96000,128000]:
                V0,V1=[obs.loc[(r.id,r.window,r.mode,n,u),'V'] for u in [0,1]]
                a.append((V1-V0)/(V1+V0))
            l,b=a
            sgn=int(np.sign(b)) if l*b>0 and abs(b)>max(1e-6,5*abs(l-b)) else 0
            values=dict(team=team,id=r.id,window=r.window,mode=r.mode,nroots=r.nroots,s1=r.s1,s2=r.s2,mn96=l,mn128=b,leading=sgn,intervals=r.signs)
            signs=[int(k) for k in str(r.signs).split(',')]
            if r.nroots==2:
                assert sgn and signs==[sgn,-sgn,sgn]
                values.update(inside=-sgn,outside=sgn)
            out.append(values)
            if r.center==3 and r.window in pw:
                p=roots[(roots.id==r.id)&(roots.window==r.window)&(roots['mode']==r.mode)].set_index('metric')
                hi=p.loc['band0','s2'];lo=p.loc['band1','s1'];a,b=p.loc['rho','s1'],p.loc['gain','s1']
                margin.append(dict(team=team,id=r.id,mode=r.mode,window=r.window,band0_upper=hi,rho=a,gain=b,band1_lower=lo,beta=r.s_beta,gap=b-a,beta_minus_gain=r.s_beta-b,both_out=(hi<min(a,b)<max(a,b)<lo)))
        q=common(team,'quality');o=common(team,'observations')
        for group,g in [('primary',o[o.window.isin(pw)]),('edges+two_stacks',o),('dense',q)]:
            if group=='dense':
                h.append(dict(team=team,scope=group,col=g.colmax.max(),condition=g.condition.max(),sym=g.sym.max()))
            else:h.append(dict(team=team,scope=group,col=g.col.max(),grid=g.grid.max(),closure=g.closure.max(),max_dev=g.dev.max()))
    q=pd.DataFrame(out);put(q,'posthoc_order');put(pd.DataFrame(h),'B_quality')
    u=q[q.window.isin(pw)&q.id.str.startswith('j1')&(q.nroots==2)]
    print(u.groupby(['team','inside']).size(),u.mn128.abs().min())
    print(u.query('team=="N" and mode=="T"').pivot(index='id',columns='window',values='mn128'))
    v=pd.DataFrame(margin);put(v,'B_gap');assert v.both_out.all()
    print(v.query('team=="N" and mode=="T"').groupby('window').gap.agg(['min','max']))
    z=rd('posthoc_signs.csv')
    for row in z.itertuples():
        a=q[(q.id==row.id)&(q.window==row.window)&(q['mode']=={'t':'T','u':'J'}[row.tangent])]
        assert len(a)==2 and ((a.s1<row.s)&(a.s2>row.s)).eq(row.slot=='inside').all()
        assert (a['inside' if row.slot=='inside' else 'outside']==row.Dsign).all()
if __name__=='__main__':main()
