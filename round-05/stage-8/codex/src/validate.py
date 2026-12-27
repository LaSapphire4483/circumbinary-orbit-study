from core import *
from projection import series
lib=setup(15)
class St(ct.Structure):
    _fields_=[(name,D)for name in ('x','y','u','v')]
lib.field.argtypes=[St,D,D,I,I,ct.POINTER(St)];lib.field.restype=D
def F(q,d,b,k):
    v=St()
    H=lib.field(St(*q),d*d,b,k,20,ct.byref(v))
    return H,np.array([v.x,v.y,v.u,v.v])
def projected(e,h,k):
    E=np.arange(512)*np.pi/256
    for i in range(10):
        M=np.arange(512)*np.pi/256
        E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    x=np.cos(E)-e+1j*np.sqrt(1-e*e)*np.sin(E);b=np.arange(128)[:,None]*np.pi/64
    p=h*np.exp(1j*b);U=.5/abs(x-p)+.5/abs(x+p)
    B=series(e,h,k);c=U-B*np.cos(k*M-2*b)
    orig=2*np.fft.fft2(U)/U.size;res=2*np.fft.fft2(c)/U.size
    return abs(orig[-2,k]-B),max(abs(orig[-2,i]-res[-2,i])for i in range(7,16) if i!=k)
checks=[];grads=[]
for k in (10,11,12):
    slope=np.log2(series(.002,.16,k)/series(.001,.16,k))
    assert abs(slope-k+2)<.001
    for h in (.14,.17,.19,.21):
        for e in (.05,.16,.24,.34,.4,.44):
            a=series(e,h,k);err,spill=projected(e,h,k)
            checks.append(dict(k=k,e=e,h=h,slope=slope,amp=a,error=err,spill=spill,fraction=err/max(2e-13,a*1e-5)))
    for ph in (1,6,9):
        z=history(ph,1230)
        for u in z[1160:1231:10]:
            q=u[3]-.5*(u[0]+u[1]);dx,dy=u[1,:2]-u[0,:2]
            d=np.hypot(dx,dy);b=np.arctan2(dy,dx)
            v,g=F(q,d,b,k)
            e,lo,a=orb(q)
            pred=mu/a*series(abs(e),.5*d/a,k)*np.cos(k*lo-(k-2)*np.angle(e)-2*b)
            np.testing.assert_allclose(v,pred,rtol=1e-9,atol=1e-14)
            jac=[]
            for r,s in enumerate(np.array([.3,.3,11.,11.])*2.e-6):
                dx=np.eye(4)[r]*s
                val=[F(q+i*dx,d,b,k)[0] for i in (-2,-1,1,2)]
                jac.append(np.array(val)@[1.,-8.,8.,-1.]/(12*s))
            gd=np.array(jac)[[2,3,0,1]]*[1,1,-1,-1]
            grads.append(dict(k=k,phase=ph,e=abs(e),error=np.linalg.norm(g-gd)/np.linalg.norm(gd)))
a=pd.DataFrame(checks);b=pd.DataFrame(grads)
a.to_csv('part2/field.csv',index=False);b.to_csv('part2/gradient.csv',index=False)
print('projection, leakage',len(a),a.fraction.max(),a.spill.max(),'gradient',len(b),b.error.max())
assert (a.fraction<1).all() and a.spill.max()<1e-12 and b.error.max()<1e-5
for ph in [1,6,9]:
    x=history(ph,1230)
    hit,ref,_=event(measures(x)[0][:,0],H*np.arange(len(x)))
    print('reference',ph,hit,ref)
    assert not np.isfinite(hit) and ref<140
