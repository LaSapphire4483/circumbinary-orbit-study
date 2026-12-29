"""Control cases and independent observations of the archived raw solutions."""
from analyze import *
from initial_observer import observe
def seen(x):
    return pd.read_csv(x+'.csv',float_precision='round_trip',keep_default_na=False)
def tests():
    r=np.array([0,180,181,180,170,-185,-197,-215,-180,170.])
    t=np.arange(len(r))/10
    b,z,w=samples(t,r,{})
    assert b['entries']==2 and b['returns']==2 and b['first']==.2 and b['last_exit']==.5
    assert np.isclose(w[0]['lower_yr'],.1*H) and np.isclose(w[0]['upper_yr'],.3*H) and np.isinf(w[1]['upper_yr'])
    assert [v['kind'] for v in z]==['entry','return','reexit','return']
    clocks=list(boundaries(r,r,'test',1))
    assert [q['T'] for q in clocks]==[1302,1305,1305,1302]
    assert [q['cut'] for q in clocks]==[1309,1308,1307,1309]
    assert list(boundaries(r*0,r*0,'test',1))[0]['T']==-1
    for m in [2000,8000,16000,32000]:
        for width in [1,5]:
            x=np.linspace(-200,300,m);y,h=boxcar(x,m,width)
            assert max(abs(y-x[h:-h]))<1e-9
            assert abs((2*h+1)-width*m*P0/H)<=1
    print('Threshold, brackets, support and filtering checks passed')
def independent(argx,b):
    cm=b[:,:2].mean(axis=1)
    _,p,_=elements(argx-cm,mu)
    _,_,l=elements(b[:,2]-cm,mu*1.03)
    return 2*(p-l)
def check():
    runs=seen('runs');g=seen('clocks');passages=seen('passages')
    assert len(runs)==8 and len(g)==32 and len(seen('effects'))==80
    out=[]
    for (n,arm),r in g.groupby(['n','arm']):
        z=raw(arm,n);p=old(arm,n)
        x=p['state'][:,:,0]
        if arm in arms[2:]:x=np.vstack([x,z['state'][1:]])
        b=clock[:len(x)]
        v=velocities(library(),x,b,arm)
        v[0]=x[0]
        for label,argx in [('raw',x),('velocity',v)]:
            q=np.concatenate([past[:1300],np.concatenate((b,argx[:,None,:]),axis=1)])
            y=np.degrees(np.unwrap(independent(q[:,3],q[:,:3])))
            t=H*np.arange(len(y));y-=np.median(y[(t>=6000)&(t<=12000)])
            delta=y[1300:]-centered_history(argx,b)
            assert max(abs(delta))<1e-6
            j,k=observe(q,H)[:2]
            rr=r.set_index('method')
            assert rr.loc[label,'T']==j
            if label=='raw':
                assert rr.loc['persistent','T']==k and rr.loc['median','T']==observe(q,H)[2]
            outside=(abs(y)>180)&(t>6000)
            j=np.flatnonzero(np.diff(outside.astype(int))==1)+1
            k=np.flatnonzero(np.diff(outside.astype(int))==-1)+1
            assert [int(i)for i in str(rr.loc[label,'entries']).split()]==list(j)
            assert [int(i)for i in str(rr.loc[label,'returns']).split()]==list(k)
            out.append(dict(arm=arm,n=n,observer=label,max_error_deg=max(abs(delta)),transitions=len(j)+len(k)))
    c=seen('cadences');q=seen('durations')
    for row in c.itertuples():
        key=lambda t:t[(t.n==row.n)&(t.arm==row.arm)&(t.observer==row.observer)&(t.rate==row.rate)&(t.filter_P0==row.filter_P0)]
        z=key(passages)
        assert len(z)==row.entries+row.returns and sum(z.kind=='return')==row.returns and len(key(q))==row.returns
        if len(z):
            assert np.allclose(z.right.to_numpy(float)-z.left.to_numpy(float),1/row.rate,rtol=1e-7,atol=1e-10)
            for event in z.itertuples():
                assert (abs(event.after)<=180)==(event.kind=='return') and (abs(event.before)>180)==(event.kind=='return')
    for row in seen('effects').itertuples():
        k=g[(g.n==row.n)&(g.method==row.method)].set_index('arm')
        f,x,y,d=[int(k.loc[i,'T']) for i in arms]
        assert x-f==39
        if row.contrast=='I' and row.relation=='=':
            assert 0<=y<=row.cut and 0<=d<=row.cut and d-y-39==row.segments
        if row.relation=='?':assert row.segments=='' and row.years==''
    print('alternate angular observer, maximum deg',save('check-angles',out).max_error_deg.max())
    print('complete events, passage brackets and cutoffs verified')
if __name__=='__main__':
    tests()
    if sys.argv[1:]==['score']:check()
