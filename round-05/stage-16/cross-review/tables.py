"""Prepare readable tables with individual contrasts. Validate both one-sided supplements."""
from common import *
def select():
    r=read('programs.csv');g=read('terms.csv')
    p=r.query('rate=="1_edge" and obs=="canonical"')
    c=read('traces.csv')
    compare=[];swap=[]
    for row in p.itertuples():
        a0,s,n=row.arm,row.seed,row.n
        match=r[(r.arm==a0)&(r.seed==s)&(r.n==n)]
        item=dict(arm=a0,seed=s,future=n)
        v=c[(c.arm==a0)&(c.seed==s)&(c.n==n)]
        for ch,m,tag in [('canonical','1_edge','can'),('canonical','256_dense','dense'),('velocity','1_edge','velocity'),('norm_state_dist','1_edge','distance')]:
            z=match[(match.obs==ch)&(match.rate==m)].iloc[0]
            item[tag]=z.peak_val;item[tag+'_at']=z.peak_at
        item.update(first_10=row.over_10,rms=row.rms_val,pre1800=v[v.t<=1800].gap.abs().max(),end=row.end_signed)
        compare.append(item)
    k=write('matched',compare)
    for a0,seed in product('YD',seeds):
        item=dict(arm=a0,seed=seed)
        z=g[(g.arm==a0)&(g.origin==seed[0])&(g.contrast==('b-a' if seed[1:]=='96' else 'd-c'))&(g.obs=='canonical')]
        for team in 'CN':
            u=z[z.solver==team].set_index('rate')
            for f in ['peak_val','peak_at','over_10','rms_val']:
                item[team+'_'+f]=u.loc['1_edge',f]
            item[team+'_dense']=u.loc['256_dense','peak_val']
        swap.append(item)
    write('by_grid',swap)
    attr=g.query('rate=="1_edge" and obs=="canonical"').pivot(index=['arm','origin','solver'],columns='contrast',values='peak_val').reset_index()
    attr.to_csv('factor_peaks.csv',index=False)
    w=read('windows.csv').query('contrast=="solver" and obs=="canonical" and rate=="1_edge"')
    write('epoch_peaks',w.loc[w.groupby(['arm','window']).peak_val.idxmax(),['arm','window','seed','n','peak_val','peak_at']].to_dict('records'))
    t=read(L/'audit15/post-visits.csv').query('team=="C" and n==128000 and arm=="X" and obs=="velocity"')
    print('C128 X velocity maximum duration',t.lower_days.max(),t.upper_days.max(),'vs',P0*365.25,'short by min',1440*(P0*365.25-t.upper_days.max()))
    assert t.upper_days.max()<P0*365.25
    r=read('A-local.csv');z=r[r.margin>=0]
    assert len(z)==5 and z.t.min()==1423.1009140625 and z.t.max()==1423.1009453125
    for m,g0 in read('A-offsets.csv').groupby('rate'):
        print('sampling offsets',m,'detected',int(g0.detected.sum()),'of',len(g0),'default',g0.hits.iloc[0],'last',g0['last'].iloc[0])
    for u in 'AB':
        a=read(u+'-residuals.csv');assert not a.bad.any()
        print(u,a.pairs.sum(),'matched fields, max abs diff',a.abs_max.max())
    assert read('controls.csv').shape[0]==8
    for name,ref in [('envelopes','perturbation'),('kepler_extra','post_score')]:
        v=read(C16/(name+'.csv'));write(ref,v[v.t==1520].to_dict('records'))
    print(k[['arm','seed','future','can','dense','first_10','pre1800']].to_string(index=False))
    print('norm',units[2])
if __name__=='__main__':select()
