"""Independent spot tests of scalar vs four-lane implementation and validation of tables."""
from observe import *
from contrast import table
def scalar():
    so=library();records=[]
    for i in (1699,1899):
        g=grid(i);j=i-1500
        for arm in arms:
            for seed in seeds:
                for n in G:
                    with load(f'data/{arm}_{seed}_{n}.npz')as z:
                        if i>=z['stop']:continue
                        p=z['state'][j:j+1].copy();s=z['dense'][j];r=z['stats'][j]
                    v,stat=segment(so,g,n,arm,p,256)
                    records.append(dict(arm=arm,seed=seed,n=n,leg=i,raw_equal=bits(v[:,0],s),
                      stats_equal=bits(stat[0],r),max_diff=abs(v[:,0]-s).max()))
    t=tab('scalar_check',records)
    print('scalar spot checks',len(t),'exact',(t.raw_equal&t.stats_equal).sum())
    assert t.raw_equal.all() and t.stats_equal.all()
def audit():
    runs=table('runs');evt=table('events');clk=table('clocks');s=table('samples');e=table('edges')
    logs=pd.concat([clk,s],ignore_index=True)
    assert len(runs)==16 and len(logs)==128
    assert (runs.guard.eq(0)&runs.timeout.eq(False)).equals(runs['last']==1900)
    assert (runs.steps==runs.n*(runs['last']-1500)).all()
    assert len(e)==(runs['last']-1499).sum()
    for d in logs.itertuples():
        x=evt[(evt.arm==d.arm)&(evt.seed==d.seed)&(evt.n==d.n)&(evt.clock==d.clock)]
        cut=runs[(runs.arm==d.arm)&(runs.seed==d.seed)&(runs.n==d.n)]['last'].iloc[0]
        assert d.cut==cut-{'median':1,'persistent':2}.get(d.clock,0)
        assert len(x)==d.exits+d.returns and (d.T==-1)==(len(x)==0)
        if len(x):
            assert x.right.iloc[0]==d.T and x.event.iloc[0]=='first'
            assert (x.right>x.left).all() and x.right.is_monotonic_increasing and x.sign.iloc[0]==d.sign
    assert (s.wind<1e-6).all()
    for (a,seed,n),df in e.groupby(['arm','seed','n']):
        assert np.array_equal(df.t,np.arange(1500,1500+len(df)))
        assert bits(np.ascontiguousarray(df[['x','y','px','py']].to_numpy()),load(f'data/{a}_{seed}_{n}.npz')['state'])
        i=(s.arm==a)&(s.seed==seed)&(s.n==n)
        for mode in ['canonical','velocity']:
            peaks=s[i].set_index('clock').peak_after1500
            assert peaks[mode+'_256']+1e-7>=peaks[mode+'_64'] and peaks[mode+'_64']+1e-7>=abs(df[mode]).max()
    for row in table('gaps').query('window=="1500-1900"').itertuples():
        def profile(name):
            a,s,n=name.split('_')
            return e[(e.arm==a)&(e.seed==s)&(e.n==int(n))&(e.t<=row.cut)].set_index('t')[row.obs]
        y=profile(row.right)-profile(row.left)
        assert y.abs().idxmax()==row.peak_at and y.abs().max()==row.peak
        assert abs((y.pow(2).sum()/len(y))**.5-row.rms)<1.e-10
        for h in [1,5,10,30,90]:
            j=y[y.abs()>h]
            assert getattr(row,'gt'+str(h))==(j.index[0] if len(j) else -1)
    f=table('factorial')
    assert abs(f.a+f.d-f.c-f.b-f.interaction).max()<1e-11
    assert abs(f.grid128+f.seed96-f.diagonal).max()<1e-11
    assert abs(f.grid96+f.seed128-f.diagonal).max()<1e-11
    c=table('cadences')
    for row in c[c.k>=8000].itertuples():
        assert row.total==row.n//row.k
    print('Boundary, sample, event, common-support, factorial and raw-state checks passed')
if __name__=='__main__':
    assert sys.argv[1] in ('scalar','audit')
    (scalar if sys.argv[1]=='scalar' else audit)()
