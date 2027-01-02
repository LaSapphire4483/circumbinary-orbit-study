"""Both archives with one gated observer. Explicitly compare Neon's published convention (D for numerator) as well."""
from pathlib import Path
import os,pandas as pd,numpy as np
N,W,C=[Path(os.environ[k]) for k in ['N','W','C']]
def rd(f):return pd.read_csv(f,float_precision='round_trip')
def src(f):return rd(N/f'data/{f}.csv')
def common(t,k):return rd(W/t/(k+'.csv'))
def put(x,f):x.to_csv(f+'.csv',index=False)
pw=['1740','late'];sw=['1730','full']
def get(name,index,nfile=None):
    aa=[common(t,name).set_index(index).sort_index() for t in 'CN']
    assert aa[0].index.is_unique and aa[0].index.equals(aa[1].index)
    if nfile:
        l=src(nfile).rename(columns={'direction':'mode','tick':'i'})
        if 'arm' in l:l['remove']=(l.arm=='r32').astype(int)
        if name=='boundaries':
            l['mode']=l.tangent.map({'t':'T','u':'J'});l['metric']=l.equation.map({'equal_rho':'rho','equal_G':'gain','rho0_2pct':'band0','rho1_2pct':'band1'})
        if name=='factorial':l['metric']=l.metric.replace({'dG':'deltaG','normG':'dG'})
        l=l.set_index(index).sort_index()
        assert l.index.is_unique and not len(l.index.difference(aa[1].index));aa.append(l)
    return aa
stats=[]
def check(kind,a,b,items):
    x=a.loc[b.index]
    for u,v in items.items():
        g=x[u]-b[v];s=g.abs()/x[u].abs().clip(lower=1)
        assert x[u].isna().equals(b[v].isna()),(kind,u,v)
        for k,fl in [('primary',x.index.get_level_values('window').isin(pw)),('all',np.ones(len(x),bool))]:
            f=g[fl].dropna()
            stats.append(dict(test=kind,scope=k,key=u,against=v,compared=len(f),different=(f!=0).sum(),max_absolute=f.abs().max(),max_scaled=s[fl].max()))
def report():
    keys=['id','window','mode']
    a,b,l=get('observations',keys+['n','remove'],'b_obs_all')
    check('obs N vs release',b,l,dict(la='la',lb='lb',rho='rho_M',rD='rho_D',dev='delta_deg',q='q',projA='phaseA',projB='phaseB',G='G_D',col='col_rel',grid='grid_D_rel'))
    check('obs C vs N',a,b,{k:k for k in ['rho','rD','q','G','dev','projA','projB','length_sq','angle_sq','la','lb']})
    for team,u in zip('CN',[a,b]):
        v=u.reset_index();p=v[v.window.isin(pw)]
        print(team,'primary D error/grid/closure',p[['col','grid','closure']].max().values,'all',v[['col','grid','closure']].max().values)
    x,y,z=get('contrast',keys,'b_contrasts_4dir')
    check('signs C vs N',x,y,{k:k for k in ['sq','sr','sg','drho','drD','dG','dq','deltaG']})
    check('signs N vs release',y,z,dict(sq='dq_sign',sr='drho_sign',sg='normG_sign',drD='drho_128',dG='normG_128',dq='dq_128',deltaG='dG_128',drD96='drho_96',dG96='normG_96',dq96='dq_96'))
    flags=get('flags',keys+['remove'])
    check('sides C vs N',*flags,{'side':'side'})
    for t,flag in zip('CN',flags):
        p=flag.reset_index();p=p[p.window.isin(pw)]
        assert p.valid.all() and p.side.ne(0).all()
        q=p.pivot(index=['window','id','remove'],columns='mode',values='side')
        print(t,'band swaps', (q['T']!=q['F']).groupby(level=0).sum().to_dict())
        for h in [0,1]:
            yy=flag.xs(h,level='remove').loc[z.index].side
            assert (yy.ne(0)==z['near%d_resolved'%h]).all() and (yy.lt(0)==z['near%d_in'%h]).all()
    select=[]
    for team,u,o in zip('CN',[x,y],[a,b]):
        h=u.reset_index();h=h[h.window.isin(pw+sw)].copy();h.insert(0,'team',team)
        for arm in [0,1]:
            ob=o.xs((128000,arm),level=('n','remove'));h=h.merge(ob[['rho','G','q','rD','dev','projA','projB','length_sq','angle_sq']].add_suffix(str(arm)),left_on=keys,right_index=True)
        select.append(h)
    put(pd.concat(select),'B_four')
    f,g,h=get('factorial',['id','window','metric'],'b_factorial_decomp')
    check('factorial C vs N',f,g,{k:k for k in ['w1','w2','t1','t2','I','net','w1sign','w2sign','t1sign','t2sign','Isign']})
    check('factorial N vs release',g,h,dict(w1='weight_W_minus_T_128',w2='weight_F_minus_J_128',t1='tangent_J_minus_T_128',t2='tangent_F_minus_W_128',I='interaction_FJWT_128',net='total_F_minus_T_128'))
    ff=[]
    for t,e in zip('CN',[f,g]):
        w=e.reset_index();w=w[w.window.isin(pw+sw)].copy();w['team']=t
        for col in ['w1','w2','t1','t2','I']:w[col+'rel']=w[col]/w.net.where(w.net.abs()>1e-6)
        w['unsigned_share']=w.w1.abs()/(w.w1.abs()+w.t1.abs()+w.I.abs()).where(w.net.abs()>1e-6)
        ff.append(w)
    r=pd.concat(ff);put(r,'B_factorial')
    fn=r[(r.team=='N')&(r.center==3)&r.window.isin(pw)&(r.i!=0)&r.metric.isin(['drho','dG'])]
    print('signed shares x100',fn.groupby(['metric',np.sign(fn.i)])[['w1rel','t1rel','Irel','unsigned_share']].agg(['min','max']).mul(100).round(3).to_string())
    g1,g2,nr=get('boundaries',keys+['metric'],'b1_weight_roots')
    check('roots C vs N',g1,g2,{c:c for c in ['s1','s2','s1_96','s2_96','nroots','sbase','sfixed']})
    check('roots N vs release',g2,nr,dict(nroots='n_roots_128',nroots96='n_roots_96',s1='s_root1_128',s2='s_root2_128',s1_96='s_root1_96',s2_96='s_root2_96',sbase='sign_at_s1',sfixed='sign_at_sbeta'))
    assert (g1.resolved==g2.resolved).all()
    both=[]
    for team,k in zip('CN',[g1,g2]):
        u=k.reset_index();v=u[u.window.isin(pw)]
        print(team,'resolved/total',u.resolved.sum(),len(u),'primary',len(v),v.nroots.value_counts().to_dict(),'mesh misses',sum(~u.mesh_ok),sum(~v.mesh_ok),'drift',v.max_drift.max())
        u.insert(0,'team',team);both.append(u[u.window.isin(pw+sw)])
    put(pd.concat(both),'B_roots')
    s=pd.DataFrame(stats);put(s,'B_agreement')
    print(s[(s.scope=='all')&s.key.isin(['sq','sr','sg','side','nroots','sbase','sfixed','w1sign','w2sign','t1sign','t2sign','Isign'])&(s.different!=0)].to_string(index=False))
    print(s[(s.scope=='primary')&(s.test.str.endswith('C vs N'))&s.key.isin(['q','rho','dG','drho','G','s1','s2','dev'])].to_string(index=False))
if __name__=='__main__':report()
