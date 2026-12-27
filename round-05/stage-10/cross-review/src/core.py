from pathlib import Path
import os,math,sys,ctypes as ct,time,json,hashlib,numpy as np,pandas as pd
from multiprocessing import get_context
from events import event,contrast
cal=json.loads(Path('inputs/v1_calibration.json').read_text())
T=cal['t_end'];H=T/1500;mu=4*np.pi**2
A=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
J=np.ctypeslib.ndpointer(dtype=np.int32,flags='C_CONTIGUOUS')
D=ct.c_double;I=ct.c_int
def setup(arms):
    lib=ct.CDLL(str(Path(f'src/map{arms}.so').resolve()))
    lib.segment.argtypes=[A,D,I,I,A,A,A,J];lib.segment.restype=I
    return lib
def orb(q,gm=mu):
    x=q[...,0]+1j*q[...,1];v=q[...,2]+1j*q[...,3]
    a=1/(2/abs(x)-abs(v)**2/gm)
    es=(x.conj()*v).real/np.sqrt(gm*a)
    u=(v.imag-1j*v.real)*(x.conj()*v).imag/gm-x/abs(x)
    ell=np.arctan2(es,1-abs(x)/a)-es+np.angle(u)
    return u,ell,a
def measures(q):
    cm=(q[...,0,:]+q[...,1,:])*.5
    o,lo,_=orb(q[...,2,:]-cm,mu*1.03)
    z,lp,a=orb(q[...,3:,:]-cm[...,None,:])
    return z*np.exp(-1j*lo[...,None]),a
def kick(p,h):
    f=np.exp(.5*h/cal['tau_ab_4b_cal'])
    ctr=p[:2].mean(axis=0)
    p[:2]=ctr+(p[:2]-ctr)*np.array([f,f,f**-.5,f**-.5])
def constants(p):
    r=p[:3,:2];v=p[:3,2:];m=np.array([.5,.5,.03])
    E=.5*(m[:,None]*v**2).sum()-mu*sum(m[i]*m[j]/np.linalg.norm(r[i]-r[j]) for i in range(3) for j in range(i))
    return np.array([E,m@(r[:,0]*v[:,1]-r[:,1]*v[:,0])])
def history(ph,first):
    p=np.load(f'inputs/pre1230_own_p{ph:02d}.npz')
    q=p['states'];assert q.shape==(1231,4,4)
    np.testing.assert_allclose(p['time'],np.arange(1231)*H,atol=1e-8,rtol=0)
    if first>1230:
        tail=np.load('inputs/late_own_p06_w0_tol13.npz')['states']
        assert ph==6 and np.array_equal(q[-1],tail[0])
        q=np.concatenate([q[:-1],tail[:first-1229]])
    assert len(q)==first+1
    return q
def integrate(job):
    ph,k,end,n,stride,spec,fn,deadline=job;tic=time.monotonic()
    assert n%1600==n%stride==0 and stride%2==0
    spec=np.array(spec,dtype=float)
    assert spec.shape[1]==4 and np.all((spec[:,:3]>=0)&(spec[:,:3]<=1))
    assert set(spec[:,3]).issubset({6,8,10,20})
    arms=len(spec);lib=setup(arms);q=history(ph,k)
    p=np.vstack([q[-1,:3],np.tile(q[-1,3:],(arms,1))])
    out=np.empty((1600,len(p),4));err=np.zeros(arms);bad=np.zeros(arms,np.int32)
    last=np.full(arms,k);wind=np.hanning(1600);wind/=wind.sum()
    hh=[p.copy()];sm=[];peaks=[];aa=[];con=[];status='ok'
    for i in range(k,end):
        if time.monotonic()>=deadline:status='timeout';break
        kick(p,H);c0=constants(p)
        assert not lib.segment(p,H/n,n,stride,spec,out,err,bad)
        c1=constants(p);con.append(abs(c1/c0-1))
        assert np.isfinite(out[:,:3]).all()
        kick(p,H)
        with np.errstate(invalid='ignore',divide='ignore'):
            z,a=measures(out)
        ok=(np.isfinite(z)&np.isfinite(a)&(a>0)&(a<5)&(abs(z)<.99)).all(axis=0)
        bad[(bad==0)&~ok]=3
        # Guarded tracers have no back-reaction. Only complete valid segments count.
        z[:,bad!=0]=np.nan;a[:,bad!=0]=np.nan
        sm.append(wind@z); peaks.append(np.max(abs(z),axis=0));aa.append(a.mean(0))
        last[bad==0]=i+1;hh.append(p.copy())
    elapsed=time.monotonic()-tic
    np.savez_compressed(fn,states=hh,means=sm,peaks=peaks,mean_a=aa,con=con,
        last=last,failed=bad,residual=err,phase=ph,first=k,end=end,n=n,stride=stride,spec=spec,
        status=status,seconds=elapsed)
    print(fn,status,len(hh)-1,'stops',sum(bad!=0),'s',round(elapsed,1),flush=True)
def score(file):
    b=np.load(file);k=int(b['first']);ph=int(b['phase']);n=int(b['n'])
    q=history(ph,k);st=b['states'];out=[]
    assert np.array_equal(st[0,:3],q[-1,:3]) and np.all(st[0,3:]==q[-1,3])
    past=measures(q[:k])[0][:,0]
    for j,sp in enumerate(b['spec']):
        stop=int(b['last'][j]); cnt=stop-k
        z=measures(st[:cnt+1,[0,1,2,3+j]])[0][:,0];v=np.r_[past,z];t=H*np.arange(len(v))
        w=np.r_[past,z[0],b['means'][:cnt,j]];tt=t.copy();tt[k+1:]-=H*.5
        assert np.isfinite(w).all() and np.isfinite(v).all()
        raw,ref,mx=event(v,t);smooth=event(w,tt)[0]
        theta=np.unwrap(np.angle(v*v));d=np.degrees(theta-np.median(theta[(t>6000)&(t<=12000)]))
        hit=round(raw/H) if np.isfinite(raw) else -1
        side=int(np.sign(d[hit])) if hit>=0 else 0
        out.append(dict(phase=ph,n=n,stride=int(b['stride']),slot=j,w10=1-sp[0],w11=1-sp[1],w12=1-sp[2],L=int(sp[3]),
                 edge=hit,raw=raw,smooth=smooth,side=side,returns=int(np.sum(abs(d[hit:])<=180)) if hit>0 else 0,
                 max_offset=mx,reference=ref,cut=stop*H,stop=stop,fail=int(b['failed'][j]),status=str(b['status']),
                 e_peak=np.max(b['peaks'][:cnt,j],initial=abs(z[0])),e_end=abs(z[-1]),e_edge=abs(z).max(),
                 dE=max(b['con'][:,0],default=np.nan),dL=max(b['con'][:,1],default=np.nan),residual=b['residual'][j]))
    return out
