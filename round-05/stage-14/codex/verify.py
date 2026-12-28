"""Checks on previously published data. No production outcomes needed."""
import os, sys, platform, time, hashlib, ctypes as ct, subprocess
from pathlib import Path
import numpy as np
import scipy
from scipy.special import eval_legendre
import run, probes
sys.path.insert(0,'src')
from common import St, D, I, mu, orb
source=Path(os.environ.get('SRC12',run.P.parent/'codex'))
def quadrature(p,sep,beta,k):
    # Independent numerical Fourier projection in binary azimuth and eccentric anomaly.
    vec,ell,a=orb(p);e=abs(vec);M=ell-np.angle(vec)
    theta=np.arange(128)*2*np.pi/128
    E=np.arange(4096)*2*np.pi/4096
    f=np.arctan2(np.sqrt(1-e**2)*np.sin(E),np.cos(E)-e)
    r=1-e*np.cos(E)
    g=np.cos(2*f-k*(E-e*np.sin(E)))
    coef=sum(2*np.mean(eval_legendre(l,np.cos(theta))*np.cos(2*theta))*(sep/(2*a))**l*np.mean(r**(-l)*g) for l in range(2,21,2))
    amp=mu/a*coef
    return amp*np.cos(k*M+2*(np.angle(vec)-beta)),amp
def main():
    print(platform.platform(),platform.machine(),sys.version,scipy.__version__,np.__version__)
    print([s for s in Path('/proc/cpuinfo').read_text().splitlines() if s.startswith('model name')][0])
    print(subprocess.check_output(['gcc','--version'],text=True).splitlines()[0])
    print((run.P/'compile.sh').read_text())
    print('tableau',hashlib.sha256(run.A.tobytes()+run.B.tobytes()+run.C.tobytes()).hexdigest())
    print('start',*[float(v).hex() for v in run.start[3]])
    probes.check()
    lib=ct.CDLL(str(Path('src/run1.so').resolve()))
    lib.field.argtypes=[St,D,D,I,I,ct.POINTER(St)];lib.field.restype=D
    fn=lib.stage14_rhs
    fn.argtypes=[ct.c_void_p,ct.c_void_p,D,I,ct.c_void_p];fn.restype=I
    old=np.load(source/'data/K_128000.npz')
    worst=0.
    for j in [0,7,42,80,111,122,151,199]:
        b=run.anchor()[j*65,:,:,0].copy()
        planet=old['state'][j,:,0].copy()
        p=planet-.5*(b[0]+b[1]);dx,dy=b[1,:2]-b[0,:2]
        sep=np.hypot(dx,dy);beta=np.arctan2(dy,dx)
        def rhs(w,m):
            out=np.empty(4)
            assert fn(planet.ctypes.data,b.ctypes.data,w,m,out.ctypes.data)
            return out
        zero=rhs(0.,0)
        assert all(np.array_equal(zero,rhs(0.,m)) for m in range(4))
        assert np.array_equal(zero,rhs(1.,0))
        fields=[]
        for k in (10,11):
            def H(q):
                w=St();v=lib.field(St(*q),sep**2,beta,k,20,ct.byref(w))
                return v,np.array([w.x,w.y,w.u,w.v])
            v,w=H(p);fields.append(w)
            expected,amp=quadrature(p,sep,beta,k)
            ref=np.array([-w[2],-w[3],w[0],w[1]])
            errors=[]
            for h in (1e-5,1e-6,1e-7,1e-8):
                grad=np.array([(H(p+t)[0]-H(p-t)[0])/(2*h) for t in np.eye(4)*h])
                errors.append(np.linalg.norm(grad-ref)/np.linalg.norm(ref))
            residual=abs(v-expected)/max(abs(amp),1e-13)
            print('edge',1300+j,'k',k,'relative vector',min(errors),'scalar / peak',residual,'amplitude',amp)
            assert min(errors)<1e-5 and residual<1e-5
        for m in [1,2,3]:
            for f in [.3,1.]:
                val=rhs(f,m)
                target=sum(y for a,y in enumerate(fields) if m & (1<<a))
                worst=max(worst,max(abs(val-zero-f*target)))
                assert worst<2e-12
    print('worst field superposition residual',worst)
    for n in (96000,128000):
        old=np.load(source/f'data/K_{n}.npz')
        for group in (0,1):
            p,s,r=run.run((n,group,1,time.monotonic()+60,False))
            assert np.all(r[:,:,1]==0)
            if group:
                for got,expected in ((p[:,0],old['state'][:2,:,0]),(s[:,:,0],old['dense'][:1,:,:,0]),(r[:,0],old['records'][:1])):
                    print('drop10 first segment',n,'bit equal',got.tobytes()==expected.tobytes(),'max abs',np.max(np.abs(got-expected)))
            else:
                pre=s[0,:28]
                assert pre[:,0].tobytes()==pre[:,1].tobytes()
                assert not np.array_equal(s[0,-1,0],s[0,-1,1])
    print('preflight done')
if __name__=='__main__':main()
