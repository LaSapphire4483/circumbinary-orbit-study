"""Independent protocol. Paths relative to r05. Planar, AU, Julian model year, solar mass."""
import numpy as np, math, rebound, csv, time, sys, os
from scipy.optimize import root
from pathlib import Path
from multiprocessing import Pool
mu=4*math.pi**2
def read(n):
    with open('input/b3_'+n+'.csv') as f:return list(csv.DictReader(f))
def config(tag):
    z=next(x for x in read('detuning_audit') if x['system_label'].startswith('B3_heavy' if tag=='B3' else tag))
    return {k:float(v) for k,v in z.items() if k!='system_label'}
def angles(tag,i):
    if tag=='B3':
        x=next(y for y in read('paired_16_original') if int(y['phase_idx'])==i and y['model_tag'].startswith('4b_mean'))
        a=[float(x[k]) for k in ['theta0_deg','lambda_out0_deg','lambda_b0_deg','M_p0_deg']]
    else:
        a=np.random.default_rng(2026122424+int(tag[1])).uniform(0,360,(16,4))[i]
        x=next(y for y in read('independent_points') if y['system_label'].startswith(tag) and int(y['phase_idx'])==i and y['model_tag']=='4b_mean_exactcal')
    assert abs(float(x['theta0_deg'])-a[0])<1e-9
    return np.radians(a)
def cart(s):
    return np.array([(p.x,p.y,p.vx,p.vy) for p in s.particles])
def simcart(coords,dt,ias=False):
    s=rebound.Simulation();s.G=mu
    for (x,y,vx,vy),m in zip(coords,[.5,.5,0,.03]):
        s.add(m=m,x=x,y=y,vx=vx,vy=vy)
    s.move_to_com()
    if ias:
        s.integrator='ias15';s.ri_ias15.epsilon=1e-11
    else:
        s.integrator='whfast';s.ri_whfast.safe_mode=0;s.dt=dt
    return s
def vec(a):
    x,y,vx,vy=a.T
    R=x+1j*y
    return (vy-1j*vx)*(x*vy-y*vx)/mu-R/abs(R)
def init(tag,i):
    c=config(tag); theta,lo,lb,mp=angles(tag,i);b=c['a_b0_4b_cal'];a=c['a_p_res'];e=c['e0']
    varpi=lo+theta*.5; f=mp+varpi
    def pair(l):return np.array([math.cos(l),math.sin(l)])
    axis=pair(f);perp=pair(f+np.pi/2)
    star=np.r_[b*pair(lb),np.sqrt(mu/b)*pair(lb+np.pi/2)]/2
    out=np.r_[c['a_out']*pair(lo),np.sqrt(mu*(1+c['m_out'])/c['a_out'])*pair(lo+np.pi/2)]
    def state(u):
        r,vr,vt=u
        return np.stack((-star,star,np.r_[r*axis,vr*axis+vt*perp],out))
    # Approximate the R04 short-window vector with resolution independent of migration.
    # Use a fixed sampling grid per solve and a converged Cartesian root.
    r=a*(1-e*e)/(1+e*np.cos(mp)); v=np.sqrt(mu/a)
    N=max(8,round(50*(b/r)**1.5)); t=np.linspace(0,N*r**1.5,401)
    def fun(u):
        s=simcart(state(u)[:3],.000125)
        p=s.particles[2]
        dat=[]
        for tk in t:
            s.integrate(float(tk),exact_finish_time=0)
            dat.append([s.t,p.x,p.y,p.vx,p.vy])
        arr=np.array(dat);q=arr[:,1:]
        ratio=(b/u[0])**2;rate=.1875*ratio*(1+.46875*ratio)*np.sqrt(mu/u[0]**3)
        z=np.average(vec(q)*np.exp(-1j*rate*arr[:,0]),weights=np.hanning(len(arr)))
        ag=np.average(np.hypot(q[:,0],q[:,1]),weights=np.hanning(len(arr)))/(1+abs(z)**2/2)
        dz=z-e*np.exp(1j*varpi)
        return [ag/a-1,dz.real,dz.imag]
    sol=root(fun,[r,v*e*np.sin(mp),v*(1+e*np.cos(mp)+.01)],tol=1e-10)
    assert max(abs(sol.fun))<1e-7, sol
    return state(sol.x)
def label(tag,i,step):return f'{tag}_{i:02d}_{step}'
def kick(s,h):
    u,v=s.particles[0],s.particles[1]
    fac=math.expm1(h)/2;vel=math.expm1(-h/2)/2
    dx=(v.x-u.x)*fac;dy=(v.y-u.y)*fac
    dvx=(v.vx-u.vx)*vel;dvy=(v.vy-u.vy)*vel
    u.x-=dx;v.x+=dx;u.y-=dy;v.y+=dy
    u.vx-=dvx;v.vx+=dvx;u.vy-=dvy;v.vy+=dvy
    s.ri_whfast.recalculate_coordinates_this_timestep=1
def run(job):
    tag,i,step=job; dt=step*1e-6;c=config(tag)
    key=label(*job);fn='data/runs/'+key+'.npz'
    if os.path.isfile(fn):return
    initial=np.loadtxt('data/'+key.rsplit('_',1)[0]+'.txt')
    s=simcart(initial,dt);T=c['t_end'];start=time.time()
    # Symmetric kicks, 1/1500 sweep each. ~1 yr sampling. Store post-kick checkpoints.
    nseg=1500; nper=round(T/nseg)
    ts=[0.];states=[cart(s)];n=0
    for j in range(nseg):
        m=round((j+1)*T/(dt*nseg))-n
        h=dt*m/(2*c['tau_ab_4b_cal'])
        kick(s,h)
        for k in range(1,nper+1):
            s.steps(round(k*m/nper)-round((k-1)*m/nper));s.synchronize()
            if k==nper:kick(s,h)
            st=cart(s);ts.append(s.t);states.append(st)
        n+=m
        if np.linalg.norm(st[2,:2])>5 or not np.isfinite(st).all():break
    q=np.array(states)
    z=vec(q[:,2]-q[:,:2].mean(axis=1))
    np.savez_compressed(fn,t=ts,states=q)
    print(key, 't',s.t,'emax',abs(z).max(),'efin',abs(z[-1]),'cost',time.time()-start,flush=True)
base=[('I2',0),('I2',7),('I2',15),('B3',0),('I1',0)]
if __name__=='__main__':
    for tag,i in base:
        np.savetxt(f'data/{tag}_{i:02d}.txt',init(tag,i))
    jobs=[('I2',0,250)]+[(k,i,500) for k,i in base]
    if len(sys.argv)>1:jobs=[(k,int(i),int(h)) for k,i,h in (item.split(',') for item in sys.argv[1:])]
    with Pool(4) as pool:pool.map(run,jobs)
