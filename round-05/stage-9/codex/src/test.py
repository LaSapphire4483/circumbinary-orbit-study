from run import *
build('evolve')
lib=getlib()
for n,sub in [(32000,16000),(64000,16000)]:
    root=archive(9)[1381]
    p=np.vstack((root[:3],np.tile(root[3:],(8,1))))
    buf=np.full((sub+3,11,4),np.nan);out=buf[1:-1];bad=np.zeros(8,np.int32);when=bad.copy()
    keep=[];kick(p,H);out[0]=p
    m=np.zeros((8,24))
    assert not lib.solve(p,n,H/n,C12,B12,dc.C[:12].copy(),out[1:],bad,when,0,omegaH,sub)
    assert np.isnan(buf[[0,-1]]).all() and np.isfinite(out).all() and np.array_equal(out[-1],p)
    lib.metrics(out,sub,0,bad,when,n,m)
    assert not bad.any() and np.isfinite(m).all() and m[1,22]==0 and m[4,22]==sub-1
    kick(p,H)
    a=np.load('part1/p9_last_32000.npz')['states'][1]
    diff=abs(a[[0,1,2,3,6,5]]-p[:6]).max()
    assert diff<2e-4
    for j in range(8):
        q=out[:,[0,1,2,3+j]]
        z,lp,_=orb(q[:,3]-q[:,:2].mean(1));lb=np.arctan2(*(q[:,1,:2]-q[:,0,:2]).T[::-1])
        psi=np.unwrap(11*lp-2*lb-9*np.angle(z))
        np.testing.assert_allclose([m[j,0],m[j,1],m[j,4]],[psi[-1]-psi[0],abs(np.diff(psi)).max(),abs(z).max()],rtol=0,atol=1e-8)
    print(n,'step-boundaries + metrics OK, max step-1 state difference vs Part 1 32k',diff)
