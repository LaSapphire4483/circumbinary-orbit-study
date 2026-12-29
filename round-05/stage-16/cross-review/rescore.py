"""Reconstruct both clocks and thresholds with the same observer. Reuse no Stage 16 scores."""
from common import *
from joint import timings
def examine():
    controls=[];rows=[];obsrows=[];clocks=[];tr=[];edges=[]
    b=background(1500,400,256)
    assert b.shape==(102401,3,4) and equal(b[::256],q[200:])
    t=1500+np.arange(len(b))/256
    for k in cases():
        team,arm,s,n=k;info=key(k)
        e,y=data(*k);x=np.vstack((e[0],y.reshape(-1,4)))
        assert equal(x[::256],e)
        side,g=origin(s)
        h,hd=get(arm,side,g,True);p15,d15=get(arm,side,g)
        assert equal(h[-1],e[0]) and equal(p15[0],e[0])
        native=(side==team and g==n)
        if native:
            if team=='C':
                with load(C16/f'data/{arm}_{s}_{n}.npz') as z,load(C/'data'/f'{arms[arm]}_{n}.npz')as u:
                    guards=equal(z['stats'],u['records'])
            else:
                with load(N16/f'data/b_states/b16_{arm}_{s}_fut{n}.npz') as z,load(N/f'data/b2_states/b15_b2_{arms[arm]}_rk8_kahan_{n}.npz')as u:
                    guards=all(equal(z[f],u[f]) for f in ['seg_steps','seg_guards','seg_reasons'])
            controls.append(dict(**info,edges=equal(p15,e),samples=equal(d15,y),guards=guards,delta=abs(d15-y).max()))
        co=obs(x,b);ve=obs(physical(x,b,arm,t),b)
        stats=checksafe(x,b,co);stats['edge_e_max']=max(co[1][::256])
        merged={};out={'x':x,'e':co[1],'a':co[2]}
        for tag,v in [('canonical',co),('velocity',ve)]:
            r=v[0];prior=oldhist(arm,s,tag)
            assert len(prior)==201 and abs(prior).max()<180
            ed=unwrap(r[::256],prior[-1])
            merged[tag]=np.r_[prior[:-1],ed]
            for m in (1,64,256):
                z=unwrap(r[::256//m],prior[-1])
                u=t[::256//m];assert len(u)==400*m+1
                w=abs(z[::m]-ed).max();assert w<1e-9
                ent,back=crossings(z)
                for ix,ls in enumerate((ent,back)):
                    for j,i in enumerate(ls):
                        tr.append(dict(**info,obs=tag,m=m,event='return' if ix else ('first' if not j else 'reexit'),
                         left=u[i-1],right=u[i],sign=np.sign(z[i-1] if ix else z[i])))
                obsrows.append(dict(**info,obs=tag,m=m,cut=u[-1],T=u[ent[0]] if len(ent)else -1,
                    sign=np.sign(z[ent[0]])if len(ent)else 0,returns=len(back),exits=len(ent),peak=abs(z).max(),at=u[abs(z).argmax()],
                    start=z[0],end=z[-1],wind=w,jump=max(abs(np.diff(z)))))
                if m==256:out[tag]=z
                if m==1:out[tag+'_edge']=ed
        for row in timings(arm,team,n,merged['canonical'],merged['velocity']):
            row.update(seed=s);clocks.append(row)
        for j in range(len(e)):
            edges.append(dict(**info,t=j+1500,can=out['canonical_edge'][j],vel=out['velocity_edge'][j]))
        np.savez(L/f'R-{ident(k)}.npz',**out)
        rows.append(dict(**info,native=native,stop=1900,legs=400,steps=400*n,guards=0,timeout=False,**stats))
    ctl=write('controls',controls);r=write('runs',rows);o=write('observations',obsrows);c=write('clocks',clocks);write('edges',edges)
    pd.DataFrame(tr,columns='solver arm seed n obs m event left right sign'.split()).to_csv('transitions.csv',index=False)
    print('controls',len(ctl),ctl[['edges','samples','guards']].sum().to_dict())
    print('runs',len(r),'steps',r.steps.sum(),'clocks',len(c),'transitions',len(tr),'max winding',o.wind.max())
    print(r.groupby(['solver','arm'])[['e_max','a_min','a_max','max_sep_ratio']].agg({'e_max':'max','a_min':'min','a_max':'max','max_sep_ratio':'max'}))
    print(o.groupby(['solver','arm','obs','m']).peak.max().unstack())
if __name__=='__main__':examine()
