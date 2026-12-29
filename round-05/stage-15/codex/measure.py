"""Recover background observations and historical clocks. Any local observation cache is disposable."""
from run import *
sys.path.insert(0,'src')
from common import archive,angle,H,mu
from initial_observer import elements
import pandas as pd
P0=np.sqrt(.3**3)
past=archive(9)
assert H==15.496846586151104 and np.array_equal(past[1300,:3],clock[0])
def save(name,rows):
    out=pd.DataFrame(rows)
    out.to_csv(name+'.csv',index=False)
    return out
def equivalent(x,y):return x.shape==y.shape and x.dtype==y.dtype and x.tobytes()==y.tobytes()
def raw(arm,n):
    return np.load(f'data/{arm}_{n}.npz',allow_pickle=False)
def dense_bg(lib,s,legs,m):
    p=np.empty((legs,m,3,4))
    for j in range(legs):
        k=s+j
        g=grid(k)
        lib.interior15(g.ctypes.data,m,p[j].ctypes.data)
        p[j,-1]=clock[k+1-1300]
    return np.vstack((clock[s-1300][None],p.reshape(-1,3,4)))
def velocities(lib,states,b,arm):
    x=np.ascontiguousarray(states);bg=np.ascontiguousarray(b)
    out=np.empty_like(x);assert len(x)==len(b)
    bad=lib.velocity15(x.ctypes.data,bg.ctypes.data,arms.index(arm),len(x),out.ctypes.data)
    assert bad==0,bad
    return out
def arg(x,b):
    q=np.concatenate([b,x[:,None,:]],axis=1)
    return angle(q)
def centered_history(x,b):
    u=np.concatenate((past[:1300],np.concatenate((b,x[:,None,:]),axis=1)))
    t=np.arange(len(u))*H
    a=np.degrees(np.unwrap(angle(u)));a-=np.median(a[(t>=6000)&(t<=12000)])
    assert not ((t[:1300]>6000)&(abs(a[:1300])>180)).any()
    return a[1300:]
def offset(x,b,initial):
    v=np.unwrap(arg(x,b))
    return np.degrees(v-v[0])+initial
def status(y):
    hit=abs(y)>180
    return np.flatnonzero(hit&~np.r_[False,hit[:-1]]),np.flatnonzero(~hit&np.r_[False,hit[:-1]])
def boundaries(a,v,arm,n):
    # The pre-1300 prefix stays inside, as does 1300.
    series={'raw':(a,1300),'median':(np.median(np.array([a[:-2],a[1:-1],a[2:]]),axis=0),1301),
        'persistent':(np.where((abs(a[1:-1])>180)&(abs(a[2:])>180),a[:-2],0.),1300),'velocity':(v,1300)}
    for k,(u,start) in series.items():
        j,r=status(u)
        render=lambda a:' '.join(map(str,a+start))
        yield dict(arm=arm,n=n,method=k,cut=start+len(u)-1,T=int(start+j[0]) if len(j) else -1,
                   sign=int(np.sign(u[j[0]])) if len(j) else 0,entries=render(j),returns=render(r),count=len(r),
                   peak_deg=max(abs(u)),peak_at=int(start+np.argmax(abs(u))),end_deg=u[-1],outside=bool(abs(u[-1])>180))
def guard(x,b):
    r=x-b[:,:2].mean(axis=1)
    e,peri,ell=elements(r,mu)
    a=1/(2/np.linalg.norm(r[:,:2],axis=1)-np.sum(r[:,2:]**2,axis=1)/mu)
    h=np.linalg.norm(b[:,1,:2]-b[:,0,:2],axis=1)/(2*a)
    j=r[:,0]*r[:,3]-r[:,1]*r[:,2]
    assert 0<a.min()<=a.max()<5 and 1e-7<e.min()<=e.max()<=.44 and h.max()<=.21 and j.min()>0
    return e,a,peri,ell,h,j
def prepare(lib,arm,n,bg):
    s,expected,m=spec[arm];z=raw(arm,n);origin=old(arm,n)
    p=z['state'];y=z['dense'];w=z['records']
    assert int(z['start'])==s and int(z['rate'])==m and str(z['arm'])==arm and int(z['n'])==n
    stop=int(z['stop']);l=stop-s
    assert 0<=l<=expected and len(p)==l+1 and y.shape==(l,m,4) and len(w) in (l,l+1)
    assert list(z['back'])==[hashes[i] for i in range(s,s+len(w))]
    assert np.isfinite(p).all() and np.isfinite(y).all() and np.all(w[:l,0]==n) and not w[:l,1].any()
    assert equivalent(y[:,-1],p[1:]) and equivalent(p[0],origin['state'][s-1300,:,0])
    assert l==expected or bool(z['timeout']) or w[-1,1]>0
    info=dict(arm=arm,n=n,start=s,stop=stop,cadence=m,steps=int(w[:,0].sum()),guard=int(w[:,1].max()),
        timeout=bool(z['timeout']),stage_e_max=max(w[:,2]),samples=l*m)
    if s<1500:
        j=s-1300;ref=origin['dense'][j:j+l,:,:,0];got=y[:,m//64-1::m//64]
        bits=equivalent(ref,got) and equivalent(p,origin['state'][j:j+l+1,:,0])
        bad=np.flatnonzero((ref!=got).any(axis=2))
        info.update(exact64=bits,first_difference=bad[0]+1 if bad.size else -1,max_abs_gap=max(abs(ref-got).ravel()))
    edge=np.concatenate((origin['state'][:s-1300,:,0],p))
    co=clock[:len(edge)]
    ve=velocities(lib,edge,co,arm);ve[0]=edge[0]
    base_a=centered_history(edge,co);base_v=centered_history(ve,co)
    x=np.vstack((p[0],y.reshape(-1,4)));b=bg[:len(x)]
    assert equivalent(x[::m],p) and equivalent(b[::m],co[s-1300:])
    vel=velocities(lib,x,b,arm)
    d=offset(x,b,base_a[s-1300]);v=offset(vel,b,base_v[s-1300])
    for tag,o,edge_a in [('can',d,base_a),('phys',v,base_v)]:
        winding=o[::m]-edge_a[s-1300:]
        turn=np.rint(winding/360)
        assert max(abs(winding-360*turn))<1e-6
        info['winding_'+tag]=int(max(abs(turn)))
    e,a,peri,ell,h,j=guard(x,b)
    info.update(e_min=e.min(),e_max=e.max(),a_min=a.min(),a_max=a.max(),ratio_max=h.max(),momentum_min=j.min())
    return info,base_a,base_v,d,v,e,a,peri,ell
def samples(t,y,scope):
    # Times measured in segment coordinates. Return to the interval includes equality.
    j,r=status(y)
    enter=[dict(kind='entry' if h==0 else 'reexit',index=i)for h,i in enumerate(j)]
    returns=[dict(kind='return',index=i)for i in r]
    events=[]
    for row in sorted(enter+returns,key=lambda x:x['index']):
        i=row['index']
        events.append(dict(**scope,kind=row['kind'],left=t[i-1] if i else np.nan,right=t[i],before=y[i-1] if i else np.nan,after=y[i]))
    dwell=[]
    for i in r:
        ends=j[j>i]
        k=int(ends[0]) if len(ends) else len(y)
        lo=(t[k-1]-t[i])*H;hi=(t[k]-t[i-1])*H if k<len(y) else np.inf
        dwell.append(dict(**scope,back=t[i],exit=t[k] if k<len(y) else np.nan,lower_yr=lo,upper_yr=hi,
                samples=k-i,deepest_deg=180-min(abs(y[i:k]))))
    lower=max((q['lower_yr'] for q in dwell),default=0.)
    upper=max((q['upper_yr'] for q in dwell),default=0.)
    def classify(d):return 'yes' if lower>=d else 'no' if upper<d else 'ambiguous'
    def before(i):return t[i-1] if i>0 else np.nan
    summary=dict(**scope,support_lo=t[0],support_hi=t[-1],first=t[j[0]] if j.size else -1,
          before_first=before(j[0]) if j.size else np.nan,sign=int(np.sign(y[j[0]])) if j.size else 0,
          returns=len(r),entries=len(j),last_exit=t[j[-1]] if j.size else -1,
          before_last=before(j[-1]) if j.size else np.nan,longest_lo_yr=lower,longest_hi_yr=upper,
          reaches_P0=classify(P0),reaches_H=classify(H),peak_deg=max(abs(y)),peak_t=t[np.argmax(abs(y))],
          end_deg=y[-1],min_margin_deg=min(abs(abs(y)-180)),max_jump=max(abs(np.diff(y)),default=0.))
    return summary,events,dwell
