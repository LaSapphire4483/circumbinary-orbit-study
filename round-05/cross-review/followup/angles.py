"""Post-hoc reconstruction of the Round 04 fixed-binary calibration.
Compare its high-e angle to changed binary separation or starting phase."""
from check import *
c=config('I2')
ag=c['a_p_res'];b0=c['ab_res_4b_mean'];w=c['w_lib_ref']/2
b1=c['a_b0_4b_cal']*np.exp(c['t_end']/c['tau_ab_4b_cal'])
def initial(b,e,deg):
    lb=np.radians(deg);v=np.sqrt(mu/ag*(1+.75*(b/ag)**2))
    star=np.exp(1j*lb)*b/2;vs=star*1j*np.sqrt(mu/b**3)
    p=np.array([star.real,star.imag,vs.real,vs.imag])
    def state(u):return np.stack([-p,p,[u[0],0,u[1],u[2]]])
    def F(u):
        s=simcart(state(u),.000125);r=u[0]
        npers=max(8,round(50*(b/r)**1.5))
        ts=np.linspace(0,npers*r**1.5,max(400,32*npers)+1)
        g=.1875*(b/r)**2*(1+.46875*(b/r)**2)*np.sqrt(mu/r**3)
        d=[];q=s.particles[2]
        for t in ts:
            if t:s.integrate(float(t),exact_finish_time=0)
            d.append([s.t,q.x,q.y,q.vx,q.vy])
        h=np.array(d);weights=np.hanning(len(ts))
        z=np.average(vec(h[:,1:])*np.exp(-1j*g*h[:,0]),weights=weights)
        a=np.average(np.hypot(h[:,1],h[:,2]),weights=weights)/(1+abs(z)**2/2)
        return np.array([a/ag-1,z.real-e,z.imag])
    u=np.array([ag*(1-e),0,v*(1+e)])
    h=np.diag([ag,v,v])*1e-4
    f=F(u)
    for j in range(8):
        if max(abs(f[0]),np.linalg.norm(f[1:]))<5e-5:break
        jac=np.stack([(F(u+d)-f)/d.max() for d in h],axis=1)
        dx=np.linalg.solve(jac,-f)
        for frac in [1,.5,.25,.125,.0625]:
            new=u+frac*dx
            if new[0]<=1.3*b or new[2]<=0:continue
            r=F(new)
            if np.linalg.norm(r)<np.linalg.norm(f):
                f,u=r,new
                break
        else:break
    return state(u),abs(f[0]),np.linalg.norm(f[1:])
def runbranch(job):
    name,b,e,deg,ias=job
    ic,err_a,err_e=initial(b,e,deg)
    n=np.sqrt(mu/b**3);T=288;dt=.004
    t=np.arange(0,T,dt);lb=np.radians(deg)+n*t
    s=simcart(ic,.000125,ias);p=s.particles[2];data=np.empty((len(t),4))
    for k,time in enumerate(t):
        if k:
            if ias:s.integrate(float(time))
            else:s.steps(32);s.synchronize()
        data[k]=p.x,p.y,p.vx,p.vy
    x,y,vx,vy=data.T;z=vec(data);R=x+1j*y
    # Validate Jacobi energy for the circular restricted problem.
    star=.5*b*np.exp(1j*lb)
    J=(vx**2+vy**2)/2-mu*.5*(1/abs(R-star)+1/abs(R+star))-n*(x*vy-y*vx)
    az=np.unwrap(np.angle(R))
    # Compute osculating mean longitude as a second estimate.
    a=1/(2/abs(R)-(vx*vx+vy*vy)/mu)
    E=np.arctan2((x*vx+y*vy)/np.sqrt(mu*a),1-abs(R)/a)
    lm=np.unwrap(np.angle(z*np.exp(1j*(E-abs(z)*np.sin(E)))))
    sl=slice(250,-250)
    def extract(ang,sig):
        trend=np.polyval(np.polyfit(t,ang,1),t)
        l=trend+gaussian_filter1d(ang-trend,sig/dt)
        pe=np.unwrap(np.angle(gaussian_filter1d(z,sig/dt)))
        return (11*l-2*lb-9*pe)[sl],pe[sl]
    psi,pe=extract(az,.16)
    alt,_=extract(lm,.08)
    g=np.polyfit(t[sl],pe,1)[0]
    q=np.polyfit(t[sl],psi,1)[0]
    amp=abs(np.average(z*np.exp(-1j*g*t),weights=np.hanning(len(z))))
    ef=np.average(abs(R),weights=np.hanning(len(z)))/(1+amp**2/2)
    with open('../inputs/round-05/neon/data/stageB_2d_precession_surface.csv') as f:
        ref=float(next(x['w_4b'] for x in csv.DictReader(f) if x['system_label'].startswith('I2') and float(x['e_free'])==e and float(x['a_b'])==b and x['has_outer']=='False'))
    vs=np.diff(psi[::100])
    key=f'{name}_{deg}_{round(e*1000):03d}_'+('ias' if ias else 'wh')
    # Save decimated continuous angles, subtract an integer number of turns for presentation.
    np.savez_compressed('data/angles/'+key+'.npz',ic=ic,t=t[sl][::10],psi=psi[::10]-2*np.pi*round(psi[0]/(2*np.pi)),alt=alt[::10])
    return dict(key=key,b=b,deg=deg,e_target=e,ias=ias,err_a=err_a,err_e=err_e,ok=max(err_e,err_a)<5e-5,
                x=ic[2,0],vx=ic[2,2],vy=ic[2,3],e_long=amp,ag_long=ef,g=g,g_Neon=ref,
                residual_W=(g-ref)/w,drift=q,span_deg=np.degrees(np.ptp(psi)),
                span_alt_deg=np.degrees(np.ptp(alt)),rev=sum(vs[1:]*vs[:-1]<0),J_rel=np.ptp(J)/abs(np.mean(J)))

if __name__=='__main__':
    Path('data/angles').mkdir(exist_ok=True,parents=True)
    jobs=[(k,b,e,0,False) for k,b in [('ref',.099606),('mid',.09870),('end',.09667)] for e in [.125,.15,.175,.2,.225]]
    jobs.extend([('ref',.099606,e,0,True) for e in [.175,.2,.225]])
    with Pool(4) as pool: rows=pool.map(runbranch,jobs)
    write('same_grid',rows)
    for r in rows: print(r['key'],r['ok'],*[round(r[k],6) for k in ['err_e','e_long','g','residual_W','span_deg','span_alt_deg','J_rel']])
