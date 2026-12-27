"""Local bridge from each saved Neon edge. Do not propagate error between segments."""
import sys,os
from pathlib import Path
here=Path(__file__).resolve().parent
N=here.parent/'neon'/'data'
os.chdir(here.parent/'codex')
sys.path.insert(0,'src')
from run import *

def fill(job):
    name,n,start,stop=job
    with np.load(N/'p2_states'/f'p9_s{start}_no10_ramp1_{name}.npz') as z:
        arc=z['states']
        assert np.isfinite(arc).all() and int(z['guard_hits'])==0
        np.testing.assert_allclose(z['t_ramp_dur'],H,atol=1e-9,rtol=0)
    j=labels.index('Nr')
    lib=getlib()
    b=np.ones(8,np.int32)
    b[j]=0
    when=np.zeros_like(b)
    buf=np.full((n+3,11,4),np.nan)
    q=buf[1:-1]
    rows=[]
    for seg in range(stop-start):
        left=arc[seg]
        p=np.vstack([left[:3],np.tile(left[3:],(8,1))])
        kick(p,H)
        q[0]=p
        rc=lib.solve(p,n,H/n,C12,B12,dc.C[:12].copy(),q[1:],b,when,seg,omegaH,n)
        assert not rc and not b[j] and np.isnan(buf[[0,-1]]).all()
        assert np.isfinite(q).all() and np.array_equal(p,q[-1])
        m=np.zeros((8,24))
        lib.metrics(q,n,seg,b,when,n,m)
        assert not b[j]
        kick(p,H)
        diff=p[[0,1,2,3+j]]-arc[seg+1]
        rows.append(dict(setting=name,n=n,end=start+1+seg,max_dx_AU=np.max(abs(diff[:,:2])),
             max_dp_AUyr=np.max(abs(diff[:,2:])),planet_dx_AU=np.linalg.norm(diff[3,:2]),
             emax=m[j,4],S10=m[j,6] if m[j,22] else np.nan,S12=m[j,14],
             over10=int(m[j,7]),over12=int(m[j,15]),joint10=int(m[j,11]),joint12=int(m[j,19])))
    return rows
if __name__=='__main__':
    args=sys.argv[1:]
    assert args in [[],['later']]
    if args:
        jobs=[(t,n,s,k) for s,k in [(1300,1390),(1360,1416),(1381,1431)]
              for t in ('tol12','tol13') for n in (32000,64000)]
    else:
        jobs=[(t,n,1230,1500) for t in ('tol12','tol13') for n in (32000,64000)]
    build('evolve')
    with get_context('fork').Pool(4) as pool:
        x=pd.DataFrame(sum(pool.map(fill,jobs,chunksize=1),[]))
    if args:
        x.insert(0,'start',[s for _,_,s,k in jobs for i in range(k-s)])
        x.to_csv(here/'later.csv',index=False)
        print(x.groupby(['start','setting','n']).max().to_string())
    else:
        x.to_csv(here/'local.csv',index=False)
        print(x.groupby(['setting','n']).max().to_string())
