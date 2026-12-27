from core import *
import subprocess
def build(name,opts=()):
    subprocess.run(['gcc','-Wall','-Wextra','-O3','-march=native','-fno-math-errno','-ffp-contract=off','-fPIC','-shared',*opts,f'src/{name}.c','-o',f'src/{name}.so','-lm'],check=True)
def loadlib(name):
    lib=ct.CDLL(str(Path(f'src/{name}.so').resolve()))
    lib.field.argtypes=[St,D,D,I,I,ct.POINTER(St)];lib.field.restype=D
    return lib
class St(ct.Structure):
    _fields_=[(x,D)for x in 'xyuv']
def archive(ph):
    init=history(ph,1230)
    f=np.load(f'inputs/p2_p{ph:02d}_L20_w11_1000_tol13.npz')
    np.testing.assert_allclose(f['time'],H*np.arange(1230,1501),atol=1e-7,rtol=0)
    assert np.array_equal(init[-1],f['states'][0])
    return np.concatenate([init[:-1],f['states']])
gm=mu
def angle(p):
    centre=.5*(p[:,0]+p[:,1])
    x,y,u,v=(p[:,3]-centre).T
    r=np.hypot(x,y); h=x*v-y*u
    phi=np.arctan2(-u*h/gm-y/r,v*h/gm-x/r)
    X,Y,U,V=(p[:,2]-centre).T
    R=np.hypot(X,Y); F=X*V-Y*U; g=1.03*gm
    a=1/(2/R-(U**2+V**2)/g)
    k=V*F/g-X/R;l=-U*F/g-Y/R
    b=1/(1+np.sqrt(1-k*k-l*l));s=(X*U+Y*V)/np.sqrt(g*a)
    lam=np.arctan2(Y/a+l+b*s*k,X/a+k-b*s*l)-s
    return 2*(phi-lam)
def outer(q):
    t=np.arange(len(q))*H
    theta=angle(q)
    inc=np.diff(theta)
    v=np.r_[0,np.cumsum(np.arctan2(np.sin(inc),np.cos(inc)))]
    d=np.degrees(v-np.median(v[(t>=6000)&(t<=12000)]))
    hits=np.flatnonzero((abs(d)>180)&(t>=6000))
    edge=int(hits[0]) if len(hits) else -1
    raw=event(measures(q)[0][:,0],t)[0]
    assert edge==(int(round(raw/H)) if np.isfinite(raw) else -1)
    return edge,d
def vcorr(lib,q,f,shift=0.):
    # The derivatives of the removed Hamiltonian enter the physical velocity.
    out=q.copy(); cm=(q[0]+q[1])/2
    dx,dy=q[1,:2]-q[0,:2]
    for k,w in enumerate(f,10):
        if w==0:continue
        a=St()
        ok=lib.field(St(*(q[3]-cm)),dx*dx+dy*dy,np.arctan2(dy,dx)+shift,k,20,ct.byref(a))
        if not np.isfinite(ok):return None
        out[3,2:]+=w*np.array([a.x,a.y])
    return out
def smooth(x,n,dt):
    w=int(round(.5/dt));w+=1-w%2
    cs=np.r_[0,(x-x[0]).cumsum()]
    return (cs[w:]-cs[:-w])/w
