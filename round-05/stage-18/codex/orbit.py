"""Audit raw snapshots without performing any orbital integration."""
from driver import *
import pandas as pd
units=np.array([.3,.3,2*np.pi/np.sqrt(.3),2*np.pi/np.sqrt(.3)])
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
