"""Independent point-mass projection, gradient, single-term removal and sham tests."""
import ctypes as ct,math,numpy as np,pandas as pd
from pathlib import Path
lib=ct.CDLL(str(Path('extra/extended.so').resolve()))
D=ct.c_double
class St(ct.Structure):
    _fields_=[(x,D) for x in 'xyuv']
lib.envelope.argtypes=[D,D,ct.POINTER(D),ct.POINTER(D)]
lib.envelope.restype=D
lib.field.argtypes=[St,D,D,ct.c_int,ct.POINTER(St)]
lib.field.restype=D
def coef(e,h):
    return lib.envelope(e*e,h*h,ct.byref(D()),ct.byref(D()))
def quadrature(e,h):
    M=(np.arange(512)*2*np.pi/512)[:,None];E=M.copy()
    for j in range(12): E-= (E-e*np.sin(E)-M)/(1-e*np.cos(E))
    beta=np.arange(128)*2*np.pi/128
    r=(np.cos(E)-e)+1j*np.sqrt(1-e*e)*np.sin(E)
    p=h*np.exp(1j*beta)
    U=.5/abs(r-p)+.5/abs(r+p)
    B=coef(e,h)
    comp=U-B*np.cos(11*M-2*beta)
    raw=2*np.fft.fft2(U)/U.size
    end=2*np.fft.fft2(comp)/U.size
    return raw[11,-2].real,abs(end[11,-2]),max(abs(raw[k,-2]-end[k,-2]) for k in [7,8,9,10,12,13,14,15])
out=[]
for h in [.14,1/6,.18,.20,.21]:
    for e in [.05,.10,.18,.24,.32,.36,.38,.4,.42,.44,.45]:
        a=coef(e,h);b,res,spill=quadrature(e,h)
        out.append(dict(alpha=h,e=e,series=a,direct=b,error=abs(a-b),residual=res,spill=spill))
z=pd.DataFrame(out)
z.to_csv('extra/check.csv',index=False)
print(z.groupby('e')[['error','residual','spill']].max().to_string())
print('worst fraction of tolerance',np.max(z.error/np.maximum(2e-13,z.direct.abs()*1e-5)))
assert (z.error<=np.maximum(2e-13,z.direct.abs()*1e-5)).all() and z.spill.max()<1.e-13
slope=math.log(coef(.02,1/6)/coef(.01,1/6))/math.log(2)
print('effective exponent',slope)
assert abs(slope-9)<.01
mu=4*np.pi**2
def value(q,beta,k):
    x,y,u,v=q
    r=np.hypot(x,y);a=1/(2/r-(u*u+v*v)/mu)
    ez=(v-1j*u)*(x*v-y*u)/mu-(x+1j*y)/r
    M=np.arctan2((x*u+y*v)/np.sqrt(mu*a),1-r/a)-(x*u+y*v)/np.sqrt(mu*a)
    return mu/a*coef(abs(ez),.05/a)*np.cos(k*M+2*(np.angle(ez)-beta))
grad=[]
for e in [.05,.12,.20,.31,.38,.43,.449]:
    for angle in np.linspace(0,6,9):
        beta=angle*1.7+.02
        a=.3;E=angle-.1
        x=a*(np.cos(E)-e);y=a*np.sqrt(1-e*e)*np.sin(E)
        u=-np.sqrt(mu/a)*np.sin(E)/(1-e*np.cos(E));v=np.sqrt(mu/a)*np.sqrt(1-e*e)*np.cos(E)/(1-e*np.cos(E))
        q=np.array([x,y,u,v]); scale=np.array([.3,.3,11.,11.])
        for k in [10,11]:
            w=St();amp=lib.field(St(*q),.01,beta,k,ct.byref(w))
            assert np.isfinite(amp)
            g=np.array([-w.u,-w.v,w.x,w.y])
            ref=np.zeros(4)
            for i in range(4):
                d=np.eye(4)[i]*scale*1e-6
                ref[i]=sum(c*value(q+s*d,beta,k) for c,s in [(1,-2),(-8,-1),(8,1),(-1,2)])/(12*d[i])
            grad.append(np.linalg.norm((g-ref)*scale)/np.linalg.norm(ref*scale))
print('max gradient error',max(grad),'n',len(grad));assert max(grad)<1e-5
