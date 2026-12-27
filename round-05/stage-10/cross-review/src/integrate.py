"""Run the registered single-tracer comparisons. Segment indices are global, local steps integral."""
from common import *
from scipy.integrate._ivp import dop853_coefficients as dc
matrix=dc.A[:12,:12].copy()
weights=dc.B.copy()
nodes=dc.C[:12].copy()
settings={'base':(None,0),'step0':(0,0),'step25':(.25,0),'step50':(.5,0),'step75':(.75,0),'step100':(1,0),
          'ramp25':(.25,.5),'ramp50':(.5,.5),'ramp75':(.75,.5),'full':(.5,1)}
def libopen():
    lib=loadlib('flow')
    lib.run.argtypes=[A,I,D,A,A,A,I,I,I];lib.run.restype=I
    lib.obs.argtypes=[A,I,I,I,I,I,A];lib.obs.restype=I
    lib.factor.argtypes=[I,D,I,I];lib.factor.restype=D
    return lib
def ticks(name,n):
    m,w=settings[name]
    if m is None:return -1,0
    l=(m-.5*w)*n
    assert int(l)==l and int(w*n)==w*n and l>=0
    return int(l),int(w*n)
def test(lib):
    assert abs(weights.sum()-1)<1e-14 and H==T/1500
    for n in (32000,64000):
        for name in settings:
            l,span=ticks(name,n)
            if l<0:
                assert lib.factor(n,1.,l,0)==0
                continue
            assert lib.factor(l-1,1.,l,span)==0 and lib.factor(l+span,0,l,span)==1
            if span:
                assert abs(lib.factor(l+span//2,0,l,span)-.5)<1e-15
            exposure=sum(lib.factor(i,.5,l,span) for i in range(n))/n
            assert abs(exposure-(1-settings[name][0]))<2e-13
    assert outer(archive(9))[0]==1385
def path(start,n,name):
    return Path('part1' if start==1360 else 'part2')/f'{name}_{n}.npz'
def follow(job):
    start,n,name,limit=job
    tic=time.monotonic()
    lib=libopen()
    l,span=ticks(name,n)
    usewidth=int(start==1360)
    arc=archive(9)
    initial=arc[start].copy()
    states=[initial]
    stats=[];dense=[];fine=[];peak=[];fractions=[]
    buf=np.full((n+3,4,4),np.nan)
    q=buf[1:-1]
    obs=np.full((n+3,8),np.nan);v=obs[1:-1]
    status='ok';bad=0
    for k in range(start,1500):
        if time.monotonic()>limit:
            status='timeout';break
        seg=k-start
        q[0]=states[-1]
        kick(q[0],H)
        initial=q[0].copy()
        before=constants(q[0])
        q[1:]=np.nan
        bad=lib.run(q,n,H/n,matrix,weights,nodes,seg,l,span)
        if bad:status='force';break
        assert np.isnan(buf[[0,-1]]).all() and np.array_equal(q[0],initial) and np.isfinite(q).all()
        err=np.abs(constants(q[-1])/before-1.)
        bad=lib.obs(q,n,seg,l,span,usewidth,v)
        if bad:status='sample';break
        assert np.isnan(obs[[0,-1]]).all() and np.isfinite(v[:,:4]).all()
        psi=np.unwrap(v[:,2:4],axis=0)
        row=[k+1,*err,v[:,0].max(),v[:,0].min(),*(psi[-1]-psi[0]),*np.max(abs(np.diff(psi,axis=0)),axis=0)]
        if usewidth:
            for j in range(2):
                r=v[1:,4+j]
                idx=1+np.nanargmax(r) if np.isfinite(r).any() else 0
                row.extend([idx,v[idx,4+j] if idx else np.nan,np.isfinite(r).sum(),(r>1).sum(),v[1:,6+j].sum()])
                peak.append(q[idx].copy())
            # Peak at each of the possible offsets on the H/500 coarse grid.
            fractions.append(np.nan_to_num(v[1:,4:6],nan=-1.).reshape(500,n//500,2).max(axis=0))
        stats.append(row)
        dense.append(q[n//64::n//64].copy())
        if seg==0:
            fine=q[::n//3200].copy()
        out=q[-1].copy();kick(out,H);states.append(out)
    cols='end dE dL emax emin psi10 psi11 jump10 jump11'.split()
    if usewidth:
        cols += 'i10 S10 count10 high10 jointly10 i12 S12 count12 high12 jointly12'.split()
    fn=path(start,n,name)
    np.savez_compressed(fn,states=states,stats=stats,cols=cols,dense=dense,fine=fine,peak=peak,offsets=fractions,
            name=name,n=n,start=start,status=status,bad=bad,clock=H*np.arange(start,start+len(states)))
    print(fn,status,start+len(states)-1,bad,round(time.monotonic()-tic,1),'s',flush=True)
if __name__=='__main__':
    start=int(sys.argv[1])
    assert start in [1360,1300]
    build('flow')
    test(libopen())
    limit=time.monotonic()+(300 if start==1360 else 600)
    arms=['base','full'] if start==1360 else list(settings.keys())
    jobs=[(start,n,name,limit) for n in [64000,32000] for name in arms]
    assert all(not path(*job[:3]).exists() for job in jobs)
    with get_context('fork').Pool(4) as pool:pool.map(follow,jobs,chunksize=1)
