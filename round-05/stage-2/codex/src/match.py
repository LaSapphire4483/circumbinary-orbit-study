"""Sealed v1 test of the inverse short-window map. AU, model year, solar mass."""
from pathlib import Path
import time, hashlib, csv, sys, math, os
from multiprocessing import Pool
import numpy as np
import rebound
from scipy.optimize import least_squares
from scipy.ndimage import gaussian_filter1d
assert rebound.__version__=='4.4.10'
a=.30943056675948644
b=.099606
mu=4*np.pi**2
nb=np.sqrt(mu/b**3)
out=Path("outputs")
def make(z,wh=False):
    s=rebound.Simulation();s.G=mu
    for j in [-1,1]:
        s.add(m=.5,x=j*b*.5,vy=j*b*.5*nb)
    s.add(m=0,x=z[0],vx=z[1],vy=z[2])
    if wh:
        s.integrator='whfast';s.ri_whfast.safe_mode=0;s.dt=.000125
    else:
        s.integrator='ias15';s.ri_ias15.epsilon=1e-11
    return s
def eccentricity(q):
    x,y,vx,vy=q.T
    rr=x+1j*y
    return (vy-1j*vx)*(x*vy-y*vx)/mu-rr/abs(rr)
def short(u,e,points,mode,details=False):
    r= a if mode in ['time','both'] else u[0]
    rho=a if mode in ['rate','both'] else u[0]
    n=max(8,int(round(50*(b/r)**1.5)))
    length=n*r**1.5
    g=.1875*(b/rho)**2*(1+.46875*(b/rho)**2)*np.sqrt(mu/rho**3)
    s=make(u);p=s.particles[2]
    t=np.linspace(0,length,points);q=np.empty((points,4))
    for j,tt in enumerate(t):
        if j:s.integrate(float(tt),exact_finish_time=1)
        q[j]=p.x,p.y,p.vx,p.vy
    w=np.hanning(points)
    z=np.average(eccentricity(q)*np.exp(-1j*g*t),weights=w)
    am=np.average(np.hypot(q[:,0],q[:,1]),weights=w)/(1+.5*abs(z)**2)
    F=np.array([am/a-1,z.real-e,z.imag])
    if details:return F,n,length,g
    return F
def one(job):
    mode,points,seed,e,init=job
    name=f'{mode}_{int(round(e*1000))}_{points}_{seed}'
    t0=time.monotonic()
    def fun(u):return short(u,e,points,mode)
    sol=least_squares(fun,init,x_scale=[.25,1,13],diff_step=2.e-7,gtol=1.e-12,ftol=1.e-13,xtol=1.e-13,
                      max_nfev=25,bounds=([.21,-4.,10],[.29,3,17]))
    u=sol.x
    f,n,L,g=short(u,e,points,mode,True)
    res=max(abs(f[0]),np.linalg.norm(f[1:]))
    return dict(name=name,mode=mode,points=points,seed=seed,e=e,x=u[0],vx=u[1],vy=u[2],
        orbits=n,length=L,demod=g,ag_error=f[0],ex_error=f[1],ey_error=f[2],res=res,
        ok=res<1.e-7,termination=sol.status,nfev=sol.nfev,condition=np.linalg.cond(sol.jac),elapsed=time.monotonic()-t0)
def test_rate(job):
    z,wh=job
    t0=time.monotonic();u=[z[k] for k in ['x','vx','vy']]
    s=make(u,wh);p=s.particles[2]
    tt=np.arange(0,144,.004);q=np.empty((len(tt),4))
    for j,t in enumerate(tt):
        if j:
            if wh:s.steps(32);s.synchronize()
            else:s.integrate(float(t),exact_finish_time=1)
        q[j]=p.x,p.y,p.vx,p.vy
    x,y,vx,vy=q.T
    ev=eccentricity(q)
    R=x+1j*y;star=b*.5*np.exp(1j*nb*tt)
    J=(vx**2+vy**2)/2-mu*.5*(1/abs(R-star)+1/abs(R+star))-nb*(x*vy-y*vx)
    near=np.minimum(abs(R-star),abs(R+star)).min()
    reg=(tt>=1)&(tt<143)
    phase=np.unwrap(np.angle(gaussian_filter1d(ev,40.)))
    az=np.unwrap(np.angle(R));lin=np.polyval(np.polyfit(tt,az,1),tt)
    lp=lin+gaussian_filter1d(az-lin,40.)
    psi=11*lp-2*nb*tt-9*phase
    def slope(m):return np.polyfit(tt[m],phase[m],1)[0]
    g=slope(reg);first=slope(reg&(tt<72));second=slope(reg&(tt>=72))
    w=np.hanning(len(tt));amp=abs(np.average(ev*np.exp(-1j*g*tt),weights=w))
    ag=np.average(abs(R),weights=w)/(1+.5*amp**2)
    code='WHFast' if wh else 'IAS15'
    name=z['name']+'_'+code
    np.savez_compressed(out/'tracks'/f'{name}.npz',initial=u,t=tt[::10],angle=psi[::10],peri=phase[::10],J=J[::10])
    return dict(name=z['name'],method=code,g=g,g1=first,g2=second,half_difference=abs(second-first),
        e_long=amp,ag_long=ag,Jacobi_energy=J[0],J_rel=np.ptp(J)/abs(J.mean()),near=near,
        span_deg=np.degrees(np.ptp(psi[reg])),elapsed=time.monotonic()-t0)
def dump(fname,rows):
    if rows:
        with open(out/fname,'w') as f:
            w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def run():
    for item in Path('seal.txt').read_text().splitlines()[2:]:
        dig,fn=item.split()
        assert hashlib.sha256(Path(fn).read_bytes()).hexdigest()==dig
    (out/'tracks').mkdir(exist_ok=True,parents=True)
    starts=[]
    for r in csv.DictReader(open('inputs/states.csv')):
        if r['fit']=='as_is' and float(r['e']) in [.175,.225]:
            starts.append((r['seed'],float(r['e']),np.array([float(r[k]) for k in ['x','vx','vy']])))
    assert len(starts)==4
    matches=[];rates=[]
    t0=time.monotonic()
    with Pool(4) as pool:
        for mode in ['original','both','time','rate']:
            if time.monotonic()-t0>300: break
            batch=pool.map(one,[(mode,p,*s) for p in [401,801] for s in starts])
            matches+=batch; dump('matches.csv',matches)
            for m in batch:print(m['name'],m['ok'],round(m['vx'],8),'res',round(m['res'],10),flush=True)
            if time.monotonic()-t0>310: break
            rates+=pool.map(test_rate,[(m,wh) for m in batch if m['ok'] for wh in [False,True]])
            dump('rates.csv',rates)
            print(mode,'total elapsed',time.monotonic()-t0,flush=True)
    print('done',time.monotonic()-t0)
if __name__=='__main__':run()
