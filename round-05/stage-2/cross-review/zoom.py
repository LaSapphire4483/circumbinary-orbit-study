"""Diagnostic only. Rebuild the Neon 4.3 AU passage with dense observations inside fixed kick intervals."""
import numpy as np,pandas as pd,os,sys,math,rebound
from pathlib import Path
from scipy.ndimage import gaussian_filter1d
repo=Path(os.getenv('REPO','../project-r05'))
v=Path(os.getenv('CODEX','../private-stage2'))/'V1'
sys.path.insert(0,str(v/'archive/round-04/src'))
from common_r4 import G_ASTRO,solve_mean_matched_planet_state,_apply_binary_homothety
r=pd.read_csv(repo/'round-05/neon/data/r4_16phase_manifest.csv')
r=r[(r.system_label=='I2_aout4p3_A6_e050')&(r.phase_idx==0)].iloc[0]
s=rebound.Simulation();s.G=G_ASTRO
s.add(m=.5);s.add(m=.5,a=float(r.a_b0_4b_cal),e=0.,f=math.radians(r.lambda_b0_deg));s.move_to_com()
p,u,_=solve_mean_matched_planet_state(a_b0=float(r.a_b0_4b_cal),target_a_g=float(r.a_p_res),target_e_free=float(r.e0),target_varpi_rad=math.radians(r.lambda_out0_deg+.5*r.theta0_deg),lambda_b0_deg=float(r.lambda_b0_deg),M_p0_deg=float(r.M_p0_deg),whfast_dt=.000125)
s.add(m=0,x=p[0],y=p[1],vx=u[0],vy=u[1])
s.add(m=.03,primary=s.com(),a=4.3,e=0.,M=math.radians(r.lambda_out0_deg));s.move_to_com()
s.integrator='ias15';s.integrator.epsilon=1e-9;s.dt=.000125
kick=max(10.,float(r.t_end)/1200);nxt=kick
def cart():
    return [(p.x,p.y,p.vx,p.vy) for p in s.particles]
def run(t,records=None):
    global nxt
    while s.t<t-1e-11:
        finish=min(nxt,t); fac=math.exp(.5*(finish-s.t)/float(r.tau_ab_4b_cal))
        _apply_binary_homothety(s,fac)
        if records is not None:
            while next_sample[0]<finish-1e-9:
                s.integrate(next_sample[0]);records.append(cart());next_sample[0]+=0.001
        s.integrate(finish);_apply_binary_homothety(s,fac)
        if s.t>=nxt-1e-9:nxt+=kick
        if records is not None and next_sample[0]<=finish+1e-8:
            records.append(cart());next_sample[0]+=0.001
for t in np.arange(20.,2800.1,20.):run(float(t))
print('at zoom',s.t,flush=True)
q=[cart()];next_sample=[2800.001]
for j,t in enumerate(np.arange(2800.,3100.+1e-9,.04)[1:]):
    next_sample[0]=2800.+.04*j+.001
    run(float(t),q)
    assert len(q)==1+(j+1)*40,(j,len(q))
q=np.array(q)
def ell(q,m):
    x,y,vx,vy=q.T;R=x+1j*y;ru=abs(R);mu=G_ASTRO*m
    a=1/(2/ru-(vx*vx+vy*vy)/mu)
    ev=(vy-1j*vx)*(x*vy-y*vx)/mu-R/ru
    E=np.arctan2((x*vx+y*vy)/np.sqrt(mu*a),1-ru/a)
    return ev,np.angle(ev)+E-abs(ev)*np.sin(E)
_,lb=ell(q[:,1]-q[:,0],1)
ep,lp=ell(q[:,2]-q[:,:2].mean(axis=1),1)
_,lo=ell(q[:,3]-q[:,:2].mean(axis=1),1.03)
o=np.load(repo/'round-05/stage-2/neon/data/timeseries/i2_migrating_p0_psi_zoom.npz')
print('max shared e deviation',np.max(abs(abs(ep[::40])-o['e_zoom'])))
def uw(a):return np.unwrap(np.angle(np.exp(1j*a)))/(2*np.pi)
psi=11*lp-2*lb-9*np.angle(ep)
for k in [1,2,4,5,8,10,20,40]:
    a=uw(psi[::k]);print('raw dt',k/1000,'net turns',a[-1]-a[0])
t=np.arange(len(q))*.001+2800
out={'t':t[::40],'raw':uw(psi)[::40],'thin':uw(psi[::40])}
for sigma in [.1,.2,.4]:
    def low(z):return gaussian_filter1d(z,sigma*1000)
    ev=low(ep)
    z=11*low(uw(lp))-2*low(uw(lb))-9*uw(np.angle(ev))
    th=2*(uw(np.angle(ev))-uw(lo))
    mask=(t>=2802)&(t<3098)
    print('filtered sigma',sigma,'net',np.diff(z[mask][[0,-1]])[0],'psi range',np.ptp(z[mask]),'theta range',np.ptp(th[mask]),'min e',min(abs(ev[mask])))
    out['meanpsi'+str(sigma)]=z[::40];out['meantheta'+str(sigma)]=th[::40]
pd.DataFrame(out).to_csv('zoom.csv',index=False)
