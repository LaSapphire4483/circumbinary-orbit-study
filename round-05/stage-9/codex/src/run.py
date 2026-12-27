from first import *
labels=['B','N','T','D','Nr','Tr','Dr','S']
weights=np.array([[0,0,0],[1,0,0],[0,.5,0],[1,.5,0],[1,0,0],[0,.5,0],[1,.5,0],[1,0,0]],float)
omegaH=.47*math.sqrt(mu/.30**3)*H
STEPS=(32000,64000)
STARTS=(1230,1381,1300,1360)
def getlib():
    l=loadlib('evolve')
    l.solve.argtypes=[A,I,D,A,A,A,A,J,J,I,D,I];l.solve.restype=I
    l.metrics.argtypes=[A,I,I,J,J,I,A];l.metrics.restype=None
    return l
def follow(job):
    start,n,sub,target,limit=job;lib=getlib()
    tic=time.monotonic()
    arc=archive(9);root=arc[start]
    p=np.vstack((root[:3],np.tile(root[3:],(8,1))))
    buffer=np.full((sub+3,11,4),-87654.0);out=buffer[1:-1];bad=np.zeros(8,np.int32);when=np.zeros(8,np.int32)
    last=np.full(8,start,dtype=int)
    states=[p.copy()];metrics=[];trans=[];con=[];status='ok'
    wind=np.hanning(1600);wind/=wind.sum()
    for k in range(start,1500):
        if time.monotonic()>limit:status='timeout';break
        kick(p,H);c0=constants(p);out[0]=p;initial=p.copy();out[1:]=np.nan
        m=np.zeros((8,24))
        ret=lib.solve(p,n,H/n,C12,B12,dc.C[:12].copy(),out[1:],bad,when,k-start,omegaH,sub)
        assert ret==0
        assert np.all(buffer[[0,-1]]==-87654.) and np.array_equal(out[0],initial)
        assert np.isfinite(out).all() and np.array_equal(out[-1],p)
        assert not np.any(out[1:]==-87654.)
        lib.metrics(out,sub,k-start,bad,when,n,m)
        c1=constants(p);kick(p,H);con.append(abs(c1/c0-1))
        assert np.isfinite(p[:3]).all()
        last[bad==0]=k+1
        m[bad!=0]=np.nan
        metrics.append(m)
        with np.errstate(invalid='ignore',divide='ignore'):
            z=measures(out[sub//1600::sub//1600])[0]
        z[:,bad!=0]=np.nan;trans.append(wind@z);states.append(p.copy())
    elapsed=time.monotonic()-tic
    name=f'{target}/s{start}_{n}.npz'
    np.savez_compressed(name,states=states,stats=metrics,trans=trans,con=con,last=last,bad=bad,when=when,
        start=start,n=n,sub=sub,status=status,elapsed=elapsed,omegaH=omegaH,arms=labels)
    print(name,status,len(metrics),np.round(elapsed,2),'s',last.tolist(),bad.tolist(),flush=True)
if __name__=='__main__':
    t=time.monotonic()
    build('evolve')
    jobs=[(s,n,16000,'part2',t+455)for s in STARTS for n in STEPS]
    jobs.sort(key=lambda j:(1500-j[0])*j[1],reverse=True)
    with get_context('fork').Pool(4)as pool:pool.map(follow,jobs,chunksize=1)
    print('wall',time.monotonic()-t)
