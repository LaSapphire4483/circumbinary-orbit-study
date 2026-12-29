"""Audit raw snapshots without performing any orbital integration."""
from driver import *
import pandas as pd
from perturb import units
mu=4*np.pi**2
def bits(x,y):
    return x.shape==y.shape and x.dtype==y.dtype and x.tobytes()==y.tobytes()
def tab(name,items,fields=None):
    t=pd.DataFrame(items,columns=fields)
    t.to_csv(name+'.csv',index=False)
    return t
def anchors(path):
    return np.fromfile(path/'anchors.bin',dtype='<f8').reshape(-1,3,4,2)[::65,:,:,0]
q=np.concatenate([anchors(P),anchors(Z)[1:]])
assert bits(q[200],anchors(Z)[0]) and q.shape==(601,3,4)
def addr(u):
    assert u.dtype==np.float64 and u.flags.c_contiguous
    return u.ctypes.data
def background(so,count):
    b=np.empty((count,256,3,4))
    for j in range(count):
        g=grid(1500+j)
        so.interior15(g.ctypes.data,256,addr(b[j]))
        b[j,-1]=q[201+j]
    u=np.concatenate([q[200:201],b.reshape(-1,3,4)])
    assert bits(u[::256],q[200:201+count]) and np.isfinite(u).all()
    return u
def el(v,g):
    # Eccentricity vector from the angular momentum. Recheck via vis-viva.
    x,y,px,py=v.T; r=np.hypot(x,y);h=x*py-y*px
    a=1/(2/r-(px**2+py**2)/g)
    k=py*h/g-x/r; l=-px*h/g-y/r
    s=(x*px+y*py)/np.sqrt(g*a)
    assert np.max(abs(k*k+l*l-((1-r/a)**2+s*s)))<1e-12
    return a,k,l,h,s
def angle(p,bg):
    c=.5*(bg[:,0]+bg[:,1]);o=bg[:,2]-c
    a,k,l,h,z=el(p-c,mu)
    R,f,g,u,s=el(o,1.03*mu)
    B=1/(1+np.sqrt(1-f*f-g*g))
    lam=np.arctan2(o[:,1]/R+g+B*s*f,o[:,0]/R+f-B*s*g)-s
    # Alternate nonsingular vs classical mean longitude, skipping circular singularities.
    nc=f*f+g*g>1e-16
    classical=np.arctan2(g,f)+np.arctan2(s,1-np.hypot(o[:,0],o[:,1])/R)-s
    err=abs(np.angle(np.exp(1j*(lam[nc]-classical[nc]))))
    assert not len(err) or err.max()<2.e-7
    e=np.hypot(k,l)
    assert e.min()>1e-9
    return 2*(np.arctan2(l,k)-lam),a,e,h
def vstate(so,p,bg,arm):
    v=np.empty_like(p)
    assert so.velocity15(addr(p),addr(bg),2+int(arm=='D'),len(p),addr(v))==0
    assert bits(p[:,:2],v[:,:2])
    return v
def unwrap(r,base):
    return base+np.rad2deg(np.unwrap(r)-r[0])
def history():
    f=load(K/'inputs/pre1230_own_p09.npz');z=load(K/'inputs/p2_p09_L20_w11_1000_tol13.npz')
    assert bits(f['states'][-1],z['states'][0])
    x=np.concatenate((f['states'][:1230],z['states'][:71]))
    t=np.r_[f['time'][:1230],z['time'][:71]]
    assert bits(x[-1,:3],q[0]) and max(abs(t-H*np.arange(1301)))<1.e-6
    r=angle(x[:,3],x[:,:3])[0]
    s=np.rad2deg(np.unwrap(r))
    s-=np.median(s[(t>=6000)&(t<=12000)])
    assert abs(s[t>6000]).max()<180
    return x[-1,3],s
def prior(so,arm,seed):
    n=int(seed[1:])*1000
    if seed[0]=='C':p=old(arm,n)['state'][:,:,0].copy()
    else:
        f=N.parents[1]/'stage-14/neon/data/b_states'/f'b14_{arms[arm]}_rk8_kahan_{n}.npz'
        p=load(f)['planet_edges']
    x,s=history()
    assert p.shape==(201,4) and bits(x,p[0]) and bits(p[-1],read(arm)[seeds.index(seed)])
    v=vstate(so,p,q[:201],arm)
    v[0]=p[0] # the historical switch had zero weight at 1300
    result={}
    for obs,state in [('canonical',p),('velocity',v)]:
        u=unwrap(angle(state,q[:201])[0],s[-1])
        assert max(abs(u))<180
        result[obs]=u
    return result
def raw(arm,seed,n):
    file=Path('data')/f'{arm}_{seed}_{n}.npz'
    with load(file) as z:
        steps,edges,dense=z['stats'],z['state'],z['dense']
        m=int(z['stop'])-1500;to=bool(z['timeout'])
        assert (str(z['arm']),str(z['seed']),int(z['n']))==(arm,seed,n)
        assert steps.shape in [(m,3),(m+1,3)] and 0<=m<=400
        assert list(z['back'])==[hashes[1500+j] for j in range(len(steps))]
        assert edges.shape==(m+1,4) and dense.shape==(m,256,4)
        assert bits(edges[0],read(arm)[seeds.index(seed)]) and bits(edges[1:],dense[:,-1])
        assert np.isfinite(dense).all() and (steps[:m,0]==n).all() and not steps[:m,1].any()
        code=int(steps[-1,1]) if len(steps)>m else 0
        assert int(m==400)+int(to)+int(bool(code))==1
        native=seed==('C'+str(n//1000))
        check={}
        for key,left,right in [('edge',edges,'state'),('dense',dense,'dense'),('stats',steps[:m],'records')]:
            check[key+'_bits']=int(bits(left,own(arm,n)[right][:len(left)])) if native else -1
        row=dict(arm=arm,seed=seed,n=n,last=m+1500,timeout=to,guard=code,
          failed_step=int(steps[-1,0]) if code else -1,steps=int(steps[:m,0].sum()),
          peak_stage_e=np.max(steps[:m,2],initial=0.),native=native,**check)
    return row,edges,np.vstack([edges[0],dense.reshape(-1,4)])
def crossing(key,t,r,bad,events,lo=1500):
    assert len(r)==len(t)==len(bad) and not bad[0]
    idx=np.flatnonzero(np.diff(bad.astype('i1')))+1
    out=idx[bad[idx]]
    for k,i in enumerate(idx):
        kind=('first' if k==0 else 'reexit') if bad[i] else 'return'
        events.append(dict(**key,event=kind,left=t[i-1],right=t[i],before=r[i-1],after=r[i],
                           sign=int(np.sign(r[i] if bad[i] else r[i-1]))))
    keep=t>=lo
    k=int(np.argmax(abs(r[keep]))) if keep.any() else None
    return dict(**key,start=t[0],cut=t[-1],T=t[out[0]] if len(out) else -1,
                sign=int(np.sign(r[out[0]])) if len(out) else 0,returns=len(idx)-len(out),exits=len(out),
                peak_after1500=abs(r[keep][k]) if k is not None else np.nan,
                peak_at=t[keep][k] if k is not None else -1,end=r[-1],peak_all=abs(r).max(),
                max_jump=np.max(abs(np.diff(r)),initial=0))
def boundary(key,can,vel,clocks,events):
    w=np.lib.stride_tricks.sliding_window_view(can,3)
    for label,x,off in [('raw',can,0),('velocity',vel,0),('median',np.median(w,axis=1),1),('persistent',can[:-2],0)]:
        bad=abs(x)>180 if label!='persistent' else (abs(w)>180).all(axis=1)
        clocks.append(crossing(dict(**key,clock=label),np.arange(len(x))+1300+off,x,bad,events))
def analyze():
    so=library()
    rows=[];ev=[];clocks=[];dense=[];edges=[];hist=[];max_leg=0;records=[]
    for arm in arms:
        for seed in seeds:
            for n in G:
                rec,edge,states=raw(arm,seed,n)
                max_leg=max(max_leg,rec['last']-1500);records.append((rec,edge,states))
    base=background(so,max_leg)
    for rec,p,x in records:
        arm,seed,n=rec['arm'],rec['seed'],rec['n']
        key=dict(arm=arm,seed=seed,n=n)
        u=prior(so,arm,seed);bg=base[:len(x)]
        v=vstate(so,x,bg,arm)
        result={}
        angles={}
        for tag,state in [('canonical',x),('velocity',v)]:
            r,a,e,h=angle(state,bg)
            ratio=np.linalg.norm(bg[:,1,:2]-bg[:,0,:2],axis=1)/(2*a)
            if tag=='canonical':
                assert h.min()>0 and a.min()>0 and a.max()<5 and e.max()<=.44 and ratio.max()<=.21
                rec.update(h_min=h.min(),ratio_max=ratio.max(),a_min=a.min(),a_max=a.max(),e_max=e.max(),e_min=e.min(),
                           a_end=a[-1],e_end=e[-1],x_end=x[-1,0],y_end=x[-1,1],px_end=x[-1,2],py_end=x[-1,3])
                result['a']=a[::256];result['e']=e[::256]
            ed=unwrap(r[::256],u[tag][-1])
            result[tag]=ed
            angles[tag]=np.r_[u[tag][:-1],ed]
            for m in [64,256]:
                z=unwrap(r[::256//m],ed[0])
                t=1500+np.arange(len(z))/m
                wind=abs(z[::m]-ed).max()
                row=crossing(dict(**key,clock=tag+'_'+str(m)),t,z,abs(z)>180,ev)
                dense.append(dict(**row,wind=wind,margin=180-row['peak_after1500'],a_min=a[::256//m].min(),
                             a_max=a[::256//m].max(),e_max=e[::256//m].max()))
                assert wind<1.e-6
        boundary(key,angles['canonical'],angles['velocity'],clocks,ev)
        for j in range(len(p)):
            edges.append(dict(**key,t=1500+j,**{k:v[j] for k,v in result.items()},**dict(zip(['x','y','px','py'],p[j]))))
        rows.append(rec)
    a=tab('runs',rows);b=tab('clocks',clocks);d=tab('samples',dense);tab('edges',edges)
    tab('events',ev,'arm seed n clock event left right before after sign'.split())
    print('runs',len(a),'completed steps',a.steps.sum(),'max winding residual',d.wind.max(),'all transitions',len(ev))
    print('native controls',a.native.sum(),'exact fields',a.loc[a.native,['edge_bits','dense_bits','stats_bits']].sum().to_list())
if __name__=='__main__':analyze()
