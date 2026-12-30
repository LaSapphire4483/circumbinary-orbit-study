"""Three strengths, two base histories, two providers, two step counts. Outputs use the old physical row convention."""
from engine import *
from functools import lru_cache
root=Path(os.environ['R'])/'round-05/stage-19/codex'
grids=(96000,128000)
modes=['Y','Yminus10','Half']
windows=[(230,290),(950,1010)]
lib=ct.CDLL(str(work/'split.so'))
lib.paired.argtypes=[ptr,i,i,i,i]+[ptr]*7
lib.rhs20.argtypes=[ptr,ptr,d,ptr,ptr,ptr]
def weights(j):
    row=centres.iloc[j];a=row.alpha
    return np.array([vec(row,'t')*np.sqrt(1-a*a),vec(row,'n')*a])
def start(j):
    assert norm(weights(j).sum(0)-v0[j])<1e-14
    return np.r_[np.tile(initial(j).ravel(),3),np.zeros(32)]
def oldfile(j,n,k):return root/'raw'/f'{modes[k]}_{j}_{n}.npz'
def oldsamples(j,n,k):
    with np.load(oldfile(j,n,k)) as z:
        assert same(z['initial'],initial(j)) and z['stopped']==1740 and z['n']==n
        return z['samples']
def runseg(j,n,q,g,seg,m,zero=0):
    w=weights(j); out=np.full((m,104),np.nan);audit=np.zeros(13)
    rc=lib.paired(address(g),n,int(seg==1720),m,zero,*map(address,[A,B,C,w,q,out,audit]))
    return rc,out,audit
def local_source_checks():
    # Off-path analytic Jacobians are evaluated by the standalone Stage 19 engine.
    checks=[]
    for j,edge,f in product(range(4),[1,10,20],[.0,.25,1.]):
        a=oldsamples(j,128000,0)[edge-1,-1];b=oldsamples(j,128000,1)[edge-1,-1]
        q=start(j);q[:24]=a.ravel();q[24:48]=b.ravel();q[48:72]=a.ravel() # unused half block must also be at this epoch
        q[72:]=np.sin(np.arange(32)+edge)
        w=weights(j);out=np.empty_like(q);bg=anchors[edge].copy();audit=np.zeros(12)
        assert lib.rhs20(address(q),address(bg),f,*map(address,[w,out,audit]))==0
        J=np.empty((2,2,4,4))
        for m,k in product(range(2),range(2)):
            c=initial(j);c[0]=[a,b][k][0];c[1:5]=np.eye(4);val=c.copy()
            assert L.sample(address(c),address(bg),m+1,f,address(val))==0
            J[m,k]=val[1:5].T
        errors=[];raw=[]
        for r,h in product(range(2),range(2)):
            s=1-r;x=[a,b][r][1:5].T@w[h];l=72+16*r+8*h
            for k,(j1,j0) in enumerate([(J[1,r],J[0,r]),(J[s,1],J[s,0])]):
                ix=slice(l+4*k,l+4*k+4)
                y=J[s,s]@q[ix];x1=j1@x;x0=j0@x
                err=norm(out[ix]-(y+(x1-x0)));raw.append(err)
                errors.append(err/max(1.,norm(x1),norm(x0)))
        checks.append(dict(center=j,seg=1720+edge,f=f,maxabs=max(raw),maxrel=max(errors)))
    f=save('records/source',checks)
    print('Independent actions',len(f),f.maxrel.max(),flush=True);assert f.maxrel.max()<=1.e-9
def pilot20():
    assert Path('records/baseline.log').read_text().strip().endswith('PASSED')
    assert 'All ephemeris blocks' in Path('records/input.log').read_text()
    local_source_checks()
    j=2;n=96000;g=grid(1720)
    for zero in (1,0):
        p=start(j)
        rc,y,diag=runseg(j,n,p,g,1720,256,zero)
        print('switch disabled',zero,'status',rc,'guards',diag,flush=True)
        assert rc==0 and diag[12]==n and same(p,y[-1])
        for k in range(2):
            a=oldsamples(j,n,0 if zero else k)[0]
            print('endpoint',k,same(y[:,24*k:24*k+24],a.reshape(-1,24)),flush=True)
            assert same(y[:,24*k:24*k+24],a.reshape(-1,24))
        if zero:
            assert same(y[:,:24],y[:,48:72]) and np.all(y[:,72:]==0)
            print('zero source and identical blocks')
    print('PASSED')
if __name__=='__main__':pilot20()
