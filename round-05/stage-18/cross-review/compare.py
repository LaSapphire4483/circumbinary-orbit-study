"""Sign-sensitive paired comparisons. Window values are RMS over exactly 5120 right endpoints."""
from responses import *
def tab(name):return pd.read_csv(Q/(name+'.csv'),float_precision='round_trip')
def ntable(name):return pd.read_csv(N18/('data/'+name+'.csv'),float_precision='round_trip')
def ctable(name):
    df=pd.read_csv(C18/(name+'.csv'),float_precision='round_trip')
    return df.query('model=="Y"') if 'model' in df else df
key=['center','seed','source','n','power','direction']
idx=key+['t']
def classify(x):
    if x>=2:return 'high'
    if x<=.5:return 'low'
    if .8<=x<=1.25:return 'near'
    return 'between'
def main():
    a=tab('response');u=tab('superposition');M=tab('matrix_check')
    g=a.query("team=='C'").merge(a.query("team=='N'"),on=idx,suffixes=('_C','_N'),validate='1:1')
    assert len(g)==2816 and g.h_C.equals(g.h_N)
    g['G_rel']=abs(g.G_N/g.G_C-1)
    g['common']=g.eligible_C&g.eligible_N
    v=['Rx','Ry','Rpx','Rpy'];diff=g[[k+'_C'for k in v]].values-g[[k+'_N'for k in v]].values
    g['R_rel']=norm(diff)/g.G_C
    for n in grids:
        ct=rawtr('C',n);nt=rawtr('N',n)
        for p in pairs.itertuples():
            def response(tr):return (tr[p.plus//32][1:]-tr[p.minus//32][1:])/scale
            m=g.query('n==@n and power==@p.power and direction==@p.direction and center==@p.center and t==0')
            assert len(m)==1
            g.loc[m.index,'R_rel']=rms(norm(response(ct)-response(nt)))/rms(norm(response(ct)))
    assert np.isfinite(g.R_rel).all()
    write('matched',g[idx+['G_C','G_N','G_rel','R_rel','E_C','E_N','mid_C','mid_N','eligible_C','eligible_N','common']])
    print('Matched differences, max relative to C');print(g.query('t in [1740,0]').groupby(['t','direction'])[['G_rel','R_rel']].max())
    print(g.query('t==1740 and direction=="direct"').groupby('seed').G_rel.max())
    print('unresolved',g.query('not common').groupby('t').size())
    print('Max difference at common and non-common edges',g[g.t>0].groupby('common')[['G_rel','R_rel']].max())
    print('A closure failure counts per edge',tab('gates').query('direction=="direct" and direct_E_max>.2').groupby(['team','center']).t.apply(list))
    e=a.query('t==1740').merge(M,on=['team']+key,validate='1:1')
    d=write('a_comparison',e.query('direction=="direct"')[['team']+key+['G','actual_gain','E','E_old','mid','signal','eligible']]);print(d.groupby(['team','seed','power'])[['G','actual_gain','E','E_old']].agg(['min','max']).to_string())
    print('M',e.groupby(['team','power']).err_planned.agg(['min','max']))
    ratios=[]
    for k,x in a.query('t in [1740,0]').groupby(['team','seed','source','n','power','t']):
        team,seed,s,n,p,t=k;x=x.set_index('direction')
        for num,den in [('direct','flat'),('flat','direct'),('flip','direct'),('swap','direct'),('swap','flat'),('swaprev','swap'),('normal','flat'),('turn','direct'),('turn0','flat')]:
            val=x.loc[num].G/x.loc[den].G
            ratios.append(dict(team=team,scope=seed,source=s,n=n,power=p,t=t,metric=num+'_over_'+den,ratio=val,level=classify(val),accepted=x.loc[[num,den]].eligible.all()))
    for k,x in a.query('t in [1740,0]').groupby(['team','direction','source','n','power','t']):
        team,d,s,n,p,t=k;x=x.set_index('seed')
        val=x.loc['C128'].G/x.loc['N96'].G
        ratios.append(dict(team=team,scope='C128/N96',source=s,n=n,power=p,t=t,metric=d,ratio=val,level=classify(val),accepted=x.eligible.all()))
    z=write('ratios',ratios);assert z.accepted.all()
    w=z.groupby(['t','scope','metric','team']).ratio.agg(['min','max']).unstack('team')
    print(w.loc[1740].to_string())
    print(w.loc[0].to_string())
    write('ranges',z.groupby(['t','scope','metric','team']).ratio.agg(['min','max']).reset_index())
    print('closure stats',u[u.t.isin([0,1740])].groupby(['team','t'])[['error','accepted']].agg({'error':'max','accepted':'sum'}))
    print('direct',u.query("t==1740 and direction=='direct'").groupby(['seed','team'])[['T','N','angle','reduction']].agg(['min','max']).to_string())
    print('mid and signal',tab('gates').query('t in [0,1740]').groupby(['team','t']).agg({'size_factor':'max','step_factor':'max','all_factor':'max','mid_max':'max','signal_min':'min'}))
if __name__=='__main__':main()
