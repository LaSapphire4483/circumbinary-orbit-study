"""Read-only loaders. External engine used for physical constants, binary readers and Kepler solution only."""
from engine import *
from functools import lru_cache
import re
NE=Path(os.environ['N']);CO=Path(os.environ['B'])
ND=NE/'data'
grids=[96000,128000];models=['Y','Yminus10']
frob=np.linalg.norm
def rms(x):return frob(x)/np.sqrt(len(x))
def mag(x):return frob(x,axis=-1)
def stack(x):return x.reshape(-1,*x.shape[2:])
def pre(a,b):return np.concatenate([a[None],b],axis=0)
def refkey(j,n,team,model='Y'):return dict(team=team,**meta(j),model=model,n=n)
def pair(j,p,d='direct'):return pairs[(pairs.center==j)&(pairs.power==p)&(pairs.direction==d)].iloc[0]
def directions(j):
    a=centres.iloc[j]
    return vec(a,'t'),vec(a,'n'),vec(a,'w'),a.alpha
def unitdiff(plus,minus):
    q=(plus-minus)/units
    return mag(q),q/mag(q)
def oldid(j,n,p=0,sign=0,d='direct'):
    h=meta(j);d=d if p else 'base'
    return f"{h['seed']}_{h['source']}_{d}_{p}_{sign}_{n}"
@lru_cache(None)
def old(team,j,n,p=0,sign=0,d='direct'):
    idx=33*j if p==0 else int(pair(j,p,d)['plus' if sign>0 else 'minus'])//32
    job=oldid(j,n,p,sign,d)
    if team=='C':
        with np.load(U/f"codex/data/{d+str(j) if p else 'base'}_{n}.npz")as z:
            k=list(z['ids']).index(job);assert z['rows'][k]==idx and not z['timeout'] and z['n']==n
            a=z['edges'][:,k];b=z['dense'][:,:,k];st=z['stats'][:,k];assert (st[:,0]==n).all() and (st[:,1]==0).all() and st[:,2].max()<.44
    else:
        with np.load(U/f'neon/data/states/{job}.npz') as z:
            assert z['completed_segs']==20 and z['total_steps']==20*n and not z['timeout'] and not z['total_guards'] and not z['guard_reason'] and (z['seg_steps']==n).all() and z['offset']==32*idx
            a=z['planet_edges'];b=z['planet_dense']
    assert same(a[0],starts[idx]) and same(a[1:],b[:,-1]) and b.shape==(20,256,4) and np.isfinite(b).all()
    return pre(a[0],stack(b))
def response(team,j,n,p,d='direct'):
    y=old(team,j,n);yp=old(team,j,n,p,1,d);ym=old(team,j,n,p,-1,d)
    h,u=unitdiff(yp[0],ym[0])
    return h,u,((yp-ym)/units)/h,((yp+ym)*.5-y)/units*2,((yp-y)+(ym-y))/units
def actual(team,j,n):
    d=(old(team,j-j%2,n)-old(team,j-j%2+1,n))/units
    return d/mag(d[0])
def interval(g,m,left=1729):
    k=int(g.argmin());t=left+np.arange(len(g))/m
    loc=np.flatnonzero((g[1:-1]<g[:-2])&(g[1:-1]<g[2:]))+1
    loc=loc[np.argsort(g[loc])];sec=[i for i in loc if i!=k];far=[i for i in sec if abs(t[i]-t[k])>=.02]
    ans=dict(cadence=m,minimum=t[k],Gmin=g[k],left=t[k-1] if k else None,Gleft=g[k-1] if k else None,
             right=t[k+1] if k+1<len(g) else None,Gright=g[k+1] if k+1<len(g) else None,censored=k in [0,len(g)-1],nvalleys=len(loc))
    for tag,s in (('second',sec),('separated',far)):
        ans[tag]=t[s[0]] if s else None; ans['G_'+tag]=g[s[0]] if s else None
    return ans
def wide(j,n,ix):
    i=j*33+ix
    with np.load(CO/f'supplement/wide_{i}_{n}.npz')as z:
        assert z['precision']>=64 and same(z['start'],starts[i]) and (z['stats'][:,2]==n).all() and (z['stats'][:,[1,3]]==0).all()
        return pre(starts[i],(z['hi'].astype(np.longdouble)+z['lo']).reshape(-1,4))
def geometry_guard(y,bg):
    rel=y-bg[:,:2].mean(1);r=rel[:,:2];v=rel[:,2:]
    inv=2/mag(r)-(v*v).sum(1)/mu;h=r[:,0]*v[:,1]-r[:,1]*v[:,0]
    e2=(1-mag(r)*inv)**2+(r*v).sum(1)**2*inv/mu
    b=.5*mag(bg[:,1,:2]-bg[:,0,:2])*inv
    assert np.isfinite(y).all() and (h>0).all() and (inv>.2).all() and (e2<=.44**2).all() and (b<=.21).all()
    return dict(hmin=h.min(),amin=1/inv.max(),amax=1/inv.min(),emax=np.sqrt(e2.max()),sep=b.max())
