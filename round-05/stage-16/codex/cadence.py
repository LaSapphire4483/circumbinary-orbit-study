"""Independent phase-offset check on the old every-step event table.
Only imports Stage 15 metadata, with immutable digests. No Stage 16 trajectory required."""
import pandas as pd, numpy as np
from driver import *
review=Path(os.getenv('PRIOR_REVIEW',K.parent/'cross-review'))
def table(name):
    f=review/name
    h=next(r.split()[0] for r in Path('records/review.sha256').read_text().splitlines() if r.split()[1]==name)
    assert digest(f.read_bytes())==h
    return pd.read_csv(f,float_precision='round_trip')
def events():
    checks=table('B-cadence.csv').query('width==0')
    details=table('post-late.csv')
    post=table('post-events.csv')
    rows=[];meta=[];cases=[]
    for (arm,team,n,obs),z in post.groupby(['arm','team','n','obs']):
        first=1383 if arm=='F' else 1422
        m=(1 if arm=='F' else 2)*n
        y=np.zeros(m+1,'i1')
        ix=np.rint((z.right.to_numpy()-first)*n).astype(int)
        assert (np.diff(ix)>0).all() and np.max(abs((z.right.to_numpy()-first)*n-ix))<1e-6
        assert np.allclose(z.left,z.right-1/n,rtol=0,atol=1e-9)
        y[ix]=1
        outside=(y.cumsum()%2).astype(bool)
        assert outside[-1] and np.array_equal(outside[ix],z.kind.values!='return')
        assert np.array_equal(outside[ix],abs(z.post.values)>180)
        j=round((1423.1009375-first)*n)
        late=np.zeros_like(outside)
        key=dict(arm=arm,team=team,n=n,obs=obs)
        if arm=='X':
            u=details.query('team==@team and n==@n and obs==@obs')
            indices=j+u['index'].to_numpy()
            assert np.array_equal(outside[indices],abs(u.theta.to_numpy())>180)
            assert outside[indices[0]] and outside[indices[-1]]
            late[indices]=~outside[indices]
            if late.any():
                l=np.flatnonzero(late)
                assert np.all(np.diff(l)==1)
                cases.append(dict(**key,first=first+l[0]/n,exit=first+(l[-1]+1)/n,points=len(l),
                 lower_hours=(len(l)-1)*H*365.25*24/n,upper_hours=(len(l)+1)*H*365.25*24/n,depth=u.margin.max()))
        for k in (64,2000,8000,16000,32000):
            skip=n//k; assert k*skip==n
            test=checks.query('team==@team and arm==@arm and n==@n and obs==@obs and rate==@k').iloc[0]
            offsets=[]
            for offset in range(skip):
                ind=np.arange(offset,m+1,skip)
                # All visits and initial and last exits are interior to these segments.
                assert not outside[ind[0]] and outside[ind[-1]]
                out=ind[1:][np.diff(outside[ind].astype(int))==1]
                back=ind[1:][np.diff(outside[ind].astype(int))==-1]
                x=dict(**key,k=k,offset=offset,stride=skip,returns=len(back),first=first+out[0]/n,
                  last=first+out[-1]/n,hits=int(late[ind].sum()))
                if offset==0:
                    assert len(back)==test.returns and abs(x['first']-test['first'])<1.e-9 and abs(x['last']-test['last'])<1.e-9
                if k>=8000:rows.append(x)
                offsets.append(x)
            t=pd.DataFrame(offsets)
            meta.append(dict(**key,k=k,total=skip,detected=(t.hits>0).sum(),aligned_hits=t.hits.iat[0],least=t.returns.min(),
              most=t.returns.max(),minlast=t['last'].min(),maxlast=t['last'].max(),span_days=np.ptp(t['last'].values)*365.25*H))
    assert len(cases)==1
    for title,z in [('offsets',rows),('cadences',meta),('grazing',cases)]:
        pd.DataFrame(z).to_csv(title+'.csv',index=False)
    print('historical series',len(meta),'offset variants',sum(x['total']for x in meta),'events in archived local X windows',len(cases))
if __name__=='__main__':events()
