"""Check release against raw endpoints and independent input invariants without another forward pass."""
from verdict import *
from pathlib import Path
def verify():
    for manifest in ['registration.sha256','raw.sha256']:
        subprocess.run(['sha256sum','--quiet','-c',manifest],check=True)
    old_control();x=csvread('gains');z=csvread('runs')
    assert len(z)==264 and z.id.is_unique and set(z.id)==set(paths.id)
    assert z.steps.sum()==591360000 and (z.guards==0).all() and not z.timeout.any()
    assert (z.samples==5121).all() and (z.cutoff==1740).all()
    assert csvread('controls').censored.all()
    raw,_=readall()
    d=csvread('direct').query('model=="Y" and t==1740').set_index(['n','center','power'])
    old=pd.read_csv(prev/'diag/end.csv',float_precision='round_trip')
    assert len(d)==len(old)==16
    old=old.set_index(['seed','source','n','eps'])
    e0=csvread('gains').query('model=="Y" and t==1740').set_index(['n','center','direction','power'])
    qd=csvread('observables');assert len(qd)==2816
    rows=[]
    for n,r in product(G,targets.itertuples()):
        a,b=(raw[n,i//32].astype(np.longdouble) for i in [r.minus,r.plus])
        sd=lambda s:np.sqrt(np.sum(s*s,axis=-1))
        y=(b-a)/units
        L=sd(y);inc=y[-1]/L[0]
        Gend=float(L[-1]/L[0])
        ix=(n,r.center,r.direction,r.power)
        v=e0.loc[ix]
        assert np.isclose(Gend,v.G,rtol=2.e-14,atol=1.e-14)
        assert abs(float(L[0])-r.step)<1.e-16
        # Independent calculation of initial osculating a from specific energy.
        def osculating(p):
            y=p[:1]-q[420,:2].astype(np.longdouble).mean(axis=0)
            return 1/(2/sd(y[:,:2])-sd(y[:,2:])**2/(4*np.arccos(np.longdouble(-1))**2))
        err=abs(float((osculating(b)-osculating(a))[0])-r.actual_da)
        assert err<2e-17
        if r.direction=='direct':
            y=d.loc[(n,r.center,r.power)]
            ov=old.loc[(r.seed,r.source,n,10.**-r.power)]
            assert abs(ov.rel-y.res)<1e-9 and abs(ov.gain-Gend)<1e-10
        rows.append(dict(n=n,center=r.center,direction=r.direction,power=r.power,G=Gend,difference=abs(Gend-v.G),initial_da_error=err))
    check=tab('precision_check',rows)
    assert len(check)==128
    print('All endpoint and initial-slope tests passed',check[['difference','initial_da_error']].max().to_dict())
    for name in ['gains','observables','quality','reconstruction','comparisons','verdict']:
        f=csvread(name)
        assert not np.isinf(f.select_dtypes(include='number').values).any()
    z=csvread('terms')
    for c in ['x','y','px','py']:assert max(abs(z['T_'+c]+z['N_'+c]-z['sum_'+c]))<1e-8
    test=csvread('verdict')
    assert len(test)==32 and (test.agree+test.counter+test.unresolved==test.cells).all()
    print('Components, counts and decisions checked')
if __name__=='__main__':verify()
