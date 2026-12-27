"""Downsample the same four segments, with exact verification against archived endpoints."""
import os,sys
from pathlib import Path
here=Path(__file__).resolve().parent
os.chdir(here.parent/'codex')
sys.path.insert(0,'src')
from run import *
from projection import series

def replay():
    n=64000
    build('evolve')
    lib=getlib()
    states=np.load(f'part2/s1381_{n}.npz')['states']
    p=states[0].copy()
    b=np.zeros(8,np.int32)
    when=b.copy()
    g=[]
    for seg in range(4):
        kick(p,H)
        buf=np.full((n+3,11,4),np.nan)
        q=buf[1:-1]
        q[0]=p
        rc=lib.solve(p,n,H/n,C12,B12,dc.C[:12].copy(),q[1:],b,when,seg,omegaH,n)
        assert not rc and not b.any() and np.isnan(buf[[0,-1]]).all()
        assert np.isfinite(q).all() and np.array_equal(p,q[-1])
        kick(p,H)
        np.testing.assert_allclose(p,states[seg+1],rtol=0,atol=1e-13)
        g.append(q[1:])
    return np.concatenate(g)

def trials(g):
    n=64000
    for arm in ['B','T','Nr','N','D','Tr','Dr']:
        j=labels.index(arm)
        q=g[:,[0,1,2,3+j]]
        e,a=measures(q)
        a=a[:,0]
        e=np.abs(e[:,0])
        d=np.linalg.norm(q[:,1,:2]-q[:,0,:2],axis=1)
        u=np.minimum(1.,np.arange(1,len(q)+1)/n)
        ramp=.5*(1-np.cos(np.pi*u)) if arm.endswith('r') else np.ones_like(u)
        w=1-weights[j,:,None]*ramp
        cc=np.array([d*(k*.5)**(2/3) for k in (10,11,12)])
        half=np.array([a*np.sqrt((16./3)*w[k-10]*abs(series(e,.5*d/a,k))) for k in (10,11,12)])
        for k in [0,2]:
            active=(w[k]*w[1]>0)
            if not active.any():continue
            S=np.where(active,(half[k]+half[1])/abs(cc[k]-cc[1]),0.)
            joint=active & (abs(a-cc[1])<half[1]) & (abs(a-cc[k])<half[k])
            high=S>1
            jumps=np.diff(np.r_[0,high,0])
            longest=max(np.where(jumps<0)[0]-np.where(jumps>0)[0],default=0)*365.25*H/n
            for stride in [1,4,128]:
                sampled=S.reshape(-1,stride)
                peaks=sampled.max(axis=0)
                counts=(sampled>1).sum(axis=0)
                yield dict(arm=arm,pair='10-11' if not k else '11-12',stride=stride,dt_days=stride*H*365.25/n,
                    min_peak=peaks.min(),max_peak=peaks.max(),offsets_above=int(sum(peaks>1)),offsets=stride,
                    min_count=counts.min(),max_count=counts.max(),joint_full=int(joint.sum()),active_full=int(active.sum()),
                    longest_days_full=longest)
if __name__=='__main__':
    x=pd.DataFrame(trials(replay()))
    x.to_csv(here/'cadence.csv',index=False)
    print(x[x.stride==128].to_string(index=False))
