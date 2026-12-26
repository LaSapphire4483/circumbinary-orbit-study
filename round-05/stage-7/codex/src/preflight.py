from maprun import *
z=np.load('inputs/known7.npz')['q']
for w in [1,3]:
    n=32000
    lib=setup(w);p=initial(z[0,:3+w])
    out=np.empty((1600,len(p),4))
    err=np.zeros(1); bad=np.zeros(len(p),np.int32)
    kick(p,H)
    assert not lib.segment(p,H/n,n,1230,4,out,err,bad)
    kick(p,H)
    ref=z[1] if w==3 else z[1,[0,1,2,3,6,9,12]]
    print(w,'known segment',abs(p-ref).max(),'midpoint',err[0],bad.sum())
    assert np.array_equal(p,ref)
    p=p*0;r=.3
    p[3:,0]=r;p[3:,3]=np.sqrt(mu/r)
    start=p.copy();per=r**1.5
    assert not lib.block(p,per*10/32000,32000,1600,1,out)
    print(w,'10 circular orbits',np.max(abs(p-start)))
    assert np.max(abs(p-start))<1e-8
    for ph,ar,n in ([(0,32000,32000),(15,64000,64000)] if w==3 else [(1,0,16000)]):
        a,t=hist(ph,ar)
        p=initial(a[1230])
        assert p.shape==(3+4*w,4) and np.isfinite(p).all()
        assert abs(t[1230]-H*1230)<.00013
        if ar:
            # Ordinary gravity only for this preflight.
            kick(p,H)
            assert not lib.block(p,H/n,n,1600,0,out)
            kick(p,H)
            print(ph,n,'unmodified reproduction',abs(p[:6]-a[1231]).max())
            assert np.array_equal(p[:6],a[1231])
