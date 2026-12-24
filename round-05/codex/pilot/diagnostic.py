"""Exploratory check of sensitivity to the short-window eccentricity convention."""
from pilot import *
from scipy.optimize import least_squares
def orbit(ab,x,dt,count=0):
    s=rebound.Simulation();s.G=mu
    s.add(m=.5);s.add(m=.5,a=ab);s.move_to_com()
    s.add(x=x[0],vx=x[1],vy=x[2],m=0)
    s.integrator='whfast';s.dt=dt
    s.ri_whfast.safe_mode=0
    p=s.particles[2]
    T=x[0]**1.5; k=max(8,round(50*ab**1.5/T))
    tgrid=np.arange(count)*.008 if count else np.linspace(0,T*k,max(400,32*k)+1)
    dat=np.empty((len(tgrid),5))
    for i,t in enumerate(tgrid):
        if i:s.integrate(float(t),exact_finish_time=0)
        dat[i]=s.t,p.x,p.y,p.vx,p.vy
    t,x,y,vx,vy=dat.T
    h=(x*vy-y*vx)/mu
    r=np.hypot(x,y)
    return t,r,(vy-1j*vx)*h-(x+1j*y)/r
def experiment(args):
    ab,e,dt=args
    def fun(x):
        t,r,z=orbit(ab,x,dt)
        q=(ab/x[0])**2
        ref=2*np.pi/x[0]**1.5*.1875*q*(1+.46875*q)
        ec=avg(z*np.exp(-1j*ref*t))
        return np.array([avg(r)/(1+.5*abs(ec)**2)/ag-1,ec.real-e,ec.imag])
    r=ag*(1-e);vv=np.sqrt(mu/r*(1+e+.1875*(ab/r)**2))
    sol=least_squares(fun,[r,0,vv],diff_step=1e-5,gtol=1e-10,max_nfev=35)
    t,r,z=orbit(ab,sol.x,dt,12000)
    a1,e1,rate=measure(t,r,z)
    half=measure(t[:6000],r[:6000],z[:6000])[2]
    return [ab,e,dt,*sol.x,a1,e1,rate,half,np.max(np.abs(sol.fun))]
if __name__=='__main__':
    with Pool(4) as pool:
        rows=pool.map(experiment,[(a,e,dt) for a in (b0,b1) for e in [.1,.15,.175,.2] for dt in (.000125,.0000625)])
    with open('sensitivity.csv','w') as f:
        out=csv.writer(f);out.writerow('ab,e,dt,x,vx,vy,ag_fit,e_fit,rate96,rate48,root_resid'.split(','));out.writerows(rows)
    for x in rows: print(' '.join('%.7g'%i for i in x))
