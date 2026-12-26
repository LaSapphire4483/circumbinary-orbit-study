"""Planar fixed-step, common massive history within each integration. Use the archive root as cwd."""
from pathlib import Path
import ctypes as ct, time,json,sys,os
import numpy as np
from multiprocessing import get_context
cal=json.loads(Path('inputs/v1_calibration.json').read_text())
T=cal['t_end'];H=T/1500;mu=4*np.pi**2
D=ct.c_double;I=ct.c_int
A=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
J=np.ctypeslib.ndpointer(dtype=np.int32,flags='C_CONTIGUOUS')
def setup(w):
    lib=ct.CDLL(str(Path(f'src/map{w}.so').resolve()))
    lib.segment.argtypes=[A,D,I,I,I,A,A,J];lib.segment.restype=I
    lib.block.argtypes=[A,D,I,I,I,A];lib.block.restype=I
    return lib
def hist(ph,ar):
    if ar:
        z=np.load(f'inputs/p{ph}_{ar}.npz')
        assert int(z['n'])==ar and str(z['status'])=='finished'
        return z['states'],z['t']
    z=np.load(f'inputs/{ph:02d}_125.npz')
    assert int(z['idx'])==ph and str(z['status'])=='finished'
    dt=float(z['step']); counts=np.array([round(k*T/(1500*dt)) for k in range(1501)])
    return np.ascontiguousarray(z['q'][:,[0,1,3,2]]),counts*dt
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
def initial(q):
    return np.vstack((q[:3],np.tile(q[3:],(4,1))))
def constants(p):
    r=p[:3,:2];v=p[:3,2:];m=np.array([.5,.5,.03])
    E=.5*(m[:,None]*v**2).sum()-mu*sum(m[i]*m[j]/np.linalg.norm(r[i]-r[j]) for i in range(3) for j in range(i))
    return np.array([E,m@(r[:,0]*v[:,1]-r[:,1]*v[:,0])])
def run(job):
    ph,ar,n,deadline=job;start=time.monotonic()
    tag=f'p{ph:02d}_{ar}_{n}'
    if start>=deadline:return 'skipped '+tag
    outname=Path('results')/(tag+'.npz')
    assert not outname.exists()
    source,t=hist(ph,ar)
    w=3 if ar else 1
    lib=setup(w)
    p=initial(source[1230]);out=np.empty((1600,len(p),4))
    err=np.zeros(1);bad=np.zeros(len(p),np.int32);last=np.full(4*w,1230)
    state=[p.copy()]; rows=[];cons=[]; edge=[t[1230]];status='finished'
    weight=np.hanning(1600);weight/=weight.sum()
    for i in range(1230,1500):
        if time.monotonic()>deadline:status='timeout';break
        h=(1231*H-t[1230]) if not ar and i==1230 else H
        kick(p,h);c0=constants(p)
        rc=lib.segment(p,h/n,n,i,4,out,err,bad)
        assert not rc
        c1=constants(p);kick(p,h);c2=constants(p)
        assert np.isfinite(p[:3+w]).all()
        if ar==n:assert np.array_equal(p[:3+w],source[i+1]),(tag,i,'archive mismatch',abs(p[:3+w]-source[i+1]).max())
        cons.append([*((c1-c0)/abs(c0)),*(c2-c1)])
        keep=(bad[3:]==0)
        last[keep]=i+1
        recorded=p.copy()
        recorded[3:][~keep]=np.nan
        state.append(recorded);edge.append((i+1)*H)
        # Weight only complete tracers. Retired tracers are never reused.
        z,a=measures(out)
        ec=weight@z
        vals=np.stack([ec.real,ec.imag,weight@a,abs(z).max(axis=0)],axis=1)
        vals[~keep]=np.nan;rows.append(vals)
    np.savez_compressed(outname,states=state,metrics=rows,edge=edge,checks=cons,failed=bad[3:],last=last,midpoint=err[0],phase=ph,archive=ar,n=n,status=status,seconds=time.monotonic()-start)
    print(tag,status,len(rows),last.min(),bad.sum(),round(time.monotonic()-start,1),flush=True)
    return tag+' '+status
if __name__=='__main__':
    stop=time.monotonic()+716
    primary=[(ph,ar,n,stop) for n in (64000,32000) for ph in (0,15) for ar in (32000,64000)]
    later=[(ph,0,n,stop) for ph in range(1,15) if ph!=7 for n in (32000,16000)]
    with get_context('fork').Pool(4) as pool:
        print(pool.map(run,primary+later,chunksize=1))
