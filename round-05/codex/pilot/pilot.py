"""Run with Python, numpy, scipy and rebound 4.4.10 from this directory."""
import numpy as np, rebound, csv
from scipy.optimize import root
from multiprocessing import Pool
mu=4*np.pi**2
with open('b3_detuning_audit.csv') as f: c=next(r for r in csv.DictReader(f) if r['system_label'].startswith('I2'))
def v(key):return float(c[key])
ag=v('a_p_res')
b0=v('ab_res_4b_mean'); b1=v('a_b0_4b_cal')*np.exp(v('t_end')/v('tau_ab_4b_cal'))
ratio=(b1/b0)**v('dlnw_dlnab_4b')
w=v('w_lib_ref')/2
n=2*np.pi*np.sqrt(1.03/4.3**3)
# symmetric conjunction, positive x near pericentre. Estimate free frequency
# from phase change of demodulated Hann-windowed eccentricity vectors.
def track(ab,dt,x,N):
    s=rebound.Simulation();s.G=mu
    s.add(m=.5);s.add(m=.5,a=ab);s.move_to_com()
    s.add(m=0,x=x[0],vy=x[1])
    s.integrator='whfast';s.dt=dt;s.ri_whfast.safe_mode=0
    dat=np.empty((N,4));p=s.particles[2]
    for i in range(N):
        if i:s.steps(round(.008/dt));s.synchronize()
        dat[i]=p.x,p.y,p.vx,p.vy
    x,y,vx,vy=dat.T
    h=(x*vy-y*vx)/mu
    r=np.hypot(x,y)
    z=(vy-1j*vx)*h-(x+1j*y)/r
    return np.arange(N)*.008,r,z
def avg(x):
    win=np.hanning(len(x))
    return (win*x).sum()/win.sum()
def measure(t,r,z,chunk=200):
    times=[];means=[]
    for start in range(0,len(t)-chunk+1,chunk):
        j=slice(start,start+chunk)
        times.append(t[j].mean());means.append(avg(z[j]*np.exp(-.71j*t[j])))
    slope=np.polyfit(times,np.unwrap(np.angle(means)),1)[0]+.71
    e=abs(avg(z*np.exp(-1j*t*slope)))
    return avg(r)/(1+e**2*.5),e,slope
def run(args):
    ab,e,dt=args
    def fun(x):
        a1,e1,_=measure(*track(ab,dt,x,1600))
        return [(a1-ag)/ag,e1-e]
    r=ag*(1-e);vv=np.sqrt(mu/r*(1+e+.1875*(ab/r)**2))
    sol=root(fun,[r,vv],tol=1e-11)
    t,r,z=track(ab,dt,sol.x,12000)
    a1,e1,rate=measure(t,r,z)
    half=measure(t[:6000],r[:6000],z[:6000])[2]
    return [ab,e,dt,*sol.x,a1,e1,rate,half,np.max(np.abs(sol.fun))]
if __name__=='__main__':
    es=[.025269,.1,.15,.175,.2]
    with Pool(4) as pool:
        rows=pool.map(run,[(a,e,dt) for a in (b0,b1) for e in es for dt in (.000125,.0000625)])
    with open('orbits.csv','w') as f:
        out=csv.writer(f);out.writerow('ab,e,dt,x,vy,ag_fit,e_fit,rate96,rate48,root_resid'.split(','));out.writerows(rows)
    print('ab',b0,b1,'ratio',ratio,'width',w,'n',n)
    for i,e in enumerate(es):
        x,y=np.array(rows[2*i:2*i+2]),np.array(rows[10+2*i:12+2*i])
        res=(y[:,7:9]-ratio*x[:,7:9])/w
        print(e,x[1,7],y[1,7],res.round(5).tolist(),'detuning',round((y[1,7]-n)/w+.2*np.sqrt(1-e*e),4),'fit',max(x[:,9].max(),y[:,9].max()))
