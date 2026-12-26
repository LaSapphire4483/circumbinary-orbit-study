"""Continued forcing from segment 1230. AU, years, solar masses. Run after sealing."""
from pathlib import Path
import hashlib,os,sys,time,ctypes as ct,json
from multiprocessing import get_context
import numpy as np
cal=json.loads(Path('inputs/v1_calibration.json').read_text())
T=cal['t_end']; H=T/1500;mu=4*np.pi**2
fac=np.exp(.5*H/cal['tau_ab_4b_cal'])
coeff=np.array([fac,fac,fac**-.5,fac**-.5])
lib=ct.CDLL(str(Path('extra/extended.so').resolve()))
arr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
lib.segment.argtypes=[arr,ct.c_double,ct.c_int,ct.c_int,ct.c_int,arr,arr]
lib.segment.restype=ct.c_int
def orb(q,gm=mu):
    x=q[...,0]+1j*q[...,1];v=q[...,2]+1j*q[...,3]
    a=1/(2/abs(x)-abs(v)**2/gm)
    es=(x.conj()*v).real/np.sqrt(gm*a)
    u=(v.imag-1j*v.real)*(x.conj()*v).imag/gm-x/abs(x)
    ell=np.arctan2(es,1-abs(x)/a)-es+np.angle(u)
    return u,ell,a
def measures(b):
    cm=(b[...,0,:]+b[...,1,:])*.5
    o,lo,_=orb(b[...,2,:]-cm,mu*1.03)
    z,lp,a=orb(b[...,3:,:]-cm[...,None,:])
    return z*np.exp(-1j*lo[...,None]),lp,lo,z,a
def kick(p):
    ctr=p[:2].mean(axis=0);p[:2]=ctr+(p[:2]-ctr)*coeff
def run(job):
    name,n,stride,limit=job
    t0=time.time(); f=np.load('inputs/'+name+'.npz')
    source=f['states']; start=1230;stop=1500
    outname=Path('extra')/('cadence' if stride==8 else 'completion')/f'{name}_{n}_{stride}.npz'
    if outname.exists():raise RuntimeError(str(outname)+' exists')
    p=np.vstack([source[start],np.tile(source[start,3:],(3,1))])
    def savehist():
        np.savez_compressed(outname,states=np.array(history),measure=np.array(rows),n=n,source=name,
            first=start,stride=stride,err=err,finish=status,elapsed=time.time()-t0)
    history=[p.copy()];rows=[];err=np.zeros(1);status='ok'
    out=np.empty((1600,len(p),4)); weights=np.hanning(1600); weights/=weights.sum()
    first=start
    if stride==4:
        z=np.load('results/'+outname.name)
        history=list(z['states']);rows=list(z['measure'])
        p=history[-1].copy();err=z['err'].copy()
        first=start+len(rows)
    for i in range(first,stop):
        if time.time()>limit:status='timeout';break
        kick(p)
        rc=lib.segment(p,H/n,n,i,stride,out,err)
        if rc:status='domain_or_midpoint_'+str(rc);break
        kick(p);history.append(p.copy())
        w,lp,lo,z,a=measures(out)
        r=out[:,1,:2]-out[:,0,:2];phi=np.arctan2(r[:,1],r[:,0])
        # psi = (11 lp - 2 phi - 9 lo) - 9 arg(z exp(-i lo)).
        vals=np.angle(np.exp(1j*(11*lp-2*phi[:,None]-9*lo[:,None])))
        t=np.unwrap(vals,axis=0)
        ec=weights@w
        ps=weights@t-9*np.angle(ec)
        freq=np.polyfit(np.arange(len(t))*H/len(t),t,1)[0]
        rows.append(np.stack([ec.real,ec.imag,weights@a,ps,freq,abs(z).max(axis=0)],axis=1))
        if (i+1)%90==0:print(name,n,stride,i+1,round(time.time()-t0,2),flush=True)
    savehist()
    print('done',name,n,stride,status,len(rows),err,round(time.time()-t0,2),flush=True)
    return status
if __name__=='__main__':
    for seal in ['protocol.sha256','code.sha256']:
        for line in Path(seal).read_text().splitlines():
            digest,name=line.split(maxsplit=1)
            assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==digest
    limit=time.time()+238
    jobs=[(f,n,s,limit) for s in [4,8] for f in ['coarse','fine'] for n in [32000,64000]]
    with get_context('fork').Pool(4) as pool: print(pool.map(run,jobs))
