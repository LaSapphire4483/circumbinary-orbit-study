"""Direct independent vector tests of all per-segment overlap quantities and a replay of the late branch."""
from run import *
from projection import series
def widths(out,j,n,seg):
    # Edge 1381. Mean elements and instantaneous nominal centers are distinct.
    q=out[1:,[0,1,2,3+j]];sub=len(q)
    e,a=measures(q);a=a[:,0];e=abs(e[:,0])
    d=np.linalg.norm(q[:,1,:2]-q[:,0,:2],axis=1)
    bare=np.array([a*np.sqrt((16./3)*abs(series(e,.5*d/a,k)))for k in (10,11,12)])
    frac=weights[j].copy()
    if j==7:frac[:]=0
    u=np.minimum(1,seg+np.arange(1,sub+1)/sub)
    mult=(1-np.cos(np.pi*u))*.5 if labels[j].endswith('r') else np.ones(sub)
    w=1.-np.outer(frac,mult)
    actual=np.sqrt(w)*bare;cc=np.array([(k*.5)**(2/3)*d for k in (10,11,12)])
    for k in (0,2):
        sep=abs(cc[k]-cc[1])
        active=(w[k]>0)&(w[1]>0)
        proxy=np.where(active,(actual[k]+actual[1])/sep,0.)
        inside=active&(abs(a-cc[1])<actual[1])&(abs(a-cc[k])<actual[k])
        crossings=np.diff(np.r_[0,proxy>1,0]);beg=np.where(crossings==1)[0];end=np.where(crossings==-1)[0]
        run=end-beg
        vals=[proxy.max(),sum(proxy>1),run[0] if len(run) and beg[0]==0 else 0,run[-1]if len(run) and end[-1]==sub else 0,
              run.max(initial=0),sum(inside),((bare[k]+bare[1])/sep).max(),proxy.sum(),sum(active)]
        yield k,vals
def check():
    lib=getlib();r=[]
    for n in STEPS:
        sub=16000
        p=archive(9)[1381];p=np.vstack([p[:3],np.tile(p[3:],(8,1))])
        bad=np.zeros(8,np.int32);when=bad.copy()
        buf=np.full((sub+3,11,4),np.nan)
        for seg in range(2):
            kick(p,H)
            q=buf[1:-1];q[:]=np.nan;q[0]=p
            rc=lib.solve(p,n,H/n,C12,B12,dc.C[:12].copy(),q[1:],bad,when,seg,omegaH,sub)
            assert not rc and not bad.any() and np.isnan(buf[[0,-1]]).all()
            assert np.isfinite(q).all() and np.array_equal(p,q[-1])
            m=np.zeros((8,24))
            lib.metrics(q,sub,seg,bad,when,n,m)
            assert not bad.any()
            kick(p,H)
            with np.load(f'part2/s1381_{n}.npz')as z:
                assert np.array_equal(p,z['states'][seg+1]) and np.array_equal(m,z['stats'][seg])
            for j,g in enumerate(labels):
                for k,vals in widths(q,j,n,seg):
                    idx=6+4*k
                    orig=np.r_[m[j,idx:idx+8],m[j,22+k//2]]
                    np.testing.assert_allclose(orig,vals,rtol=2e-11,atol=1e-10)
                    r.append(dict(n=n,seg=seg,arm=g,neighbor=k+10,max_ratio=vals[0],active=vals[8],
                                    over=vals[1],joint=vals[5],max_dev=abs(orig-vals).max()))
    x=pd.DataFrame(r)
    print('matched per-segment sets',len(x),'max absolute deviation incl sums',x.max_dev.max())
    x.to_csv('part2/width_check.csv',index=False)
if __name__=='__main__':check()
