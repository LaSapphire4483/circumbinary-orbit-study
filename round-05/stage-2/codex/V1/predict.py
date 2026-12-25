"""Use fixed, already public calibration and classifier, then independent polar dynamics."""
import sys, math, numpy as np, pandas as pd, time, json, hashlib
from pathlib import Path
from multiprocessing import Pool
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator
sys.path.insert(0,str(Path('archive/round-05/neon/src').resolve()))
import run_stageC_validation as ref
from common_r4 import solve_mean_matched_planet_state
import rebound
assert rebound.__version__=='5.2.5'
def init_state(job):
    c,i,th,lo,lb,mp=job
    b=c['a_b0_4b_cal'];v,g,st=solve_mean_matched_planet_state(b,c['a_p_res'],c['e0'],np.radians(lo+.5*th),lb,mp,whfast_dt=.000125)
    def circular(a,m,angle):
        x=a*np.exp(1j*np.radians(angle));vel=1j*x*np.sqrt(4*np.pi**2*m/a**3)
        return np.array([x.real,x.imag,vel.real,vel.imag])
    star=circular(b,1,lb)*.5
    ic=np.stack([-star,star,np.r_[v[:2],g[:2]],circular(4.,1.03,lo)])
    return ic,dict(phase=i,theta=th,lambda_out=lo,lambda_b=lb,M_p=mp,res_e=st['residual_e_vec'],res_a=st['residual_ag_rel'])
def main():
    st=time.time();d=Path('models')
    print('calibration',flush=True)
    if (d/'grid.csv').exists() and (d/'starts.npy').exists():
        c=json.loads((d/'cal.json').read_text())
        angles=np.random.default_rng(2026122455).uniform(0.,360.,(16,4))
        surf=pd.read_csv(d/'grid.csv',float_precision='round_trip')
        assert len(surf)==84 and not Path('models.sha256').exists()
        return solve(c,surf,angles,d,st)
    c=ref.calibrate_v1()
    (d/'cal.json').write_text(json.dumps(c,indent=2))
    ab=np.sort(np.unique(np.append(np.linspace(c['ab_end_4b_cal']-.0008,c['a_b0_4b_cal']+.0005,6),c['ab_res_4b_mean'])))
    es=[.005,.015,.025,.05,.075,.10,.125,.15,.175,.20,.225,.25]
    tasks=[(c['system_label'],4.,c['a_p_res'],float(b),e,c['w_bin_res_quad'],False) for b in ab for e in es]
    angles=np.random.default_rng(2026122455).uniform(0.,360.,(16,4))
    with Pool(4) as pool:
        ic,m=zip(*pool.map(init_state,[(c,i,*q) for i,q in enumerate(angles)]))
        np.save(d/'starts.npy',np.stack(ic));pd.DataFrame(m).to_csv(d/'phases.csv',index=False)
        print('starts ready, grid running',flush=True)
        surf=pd.DataFrame(pool.map(ref._measure_surface_point,tasks,chunksize=1))
    surf.to_csv(d/'grid.csv',index=False)
    print('grid done',time.time()-st,flush=True)
    return solve(c,surf,angles,d,st)
def solve(c,surf,angles,d,st):
    tab,bgrid,xx=ref.make_2d_interpolator(surf,c['system_label'])
    assert np.isfinite(tab.values).all()
    refslice=surf[(surf.a_b==c['ab_res_4b_mean'])&(surf.e_free<=.2)&surf.w_4b.notna()]
    x=refslice.e_free.to_numpy()**2;g=refslice.w_4b.to_numpy()
    curve=PchipInterpolator(np.r_[0.,x],np.r_[np.polyfit(x[:3],g[:3],1)[1],g])
    W=ref.evection_reference_scales(.03,4.,a_b_res=.1)['w_lib_ref']/2;nk=2*np.pi*np.sqrt(1.03/64);T=c['t_end'];alpha=c['dlnw_dlnab_4b']
    sc=ref.evection_reference_scales(.03,4.,a_b_res=.1)
    assert abs(nk-sc['n_out'])<1e-10 and abs(W-3.75*sc['w_zlk_res'])<1.e-10
    def b(t):return c['a_b0_4b_cal']*np.exp(t/c['tau_ab_4b_cal'])
    def fun(t,y):
        u=math.exp(2*y[0]);s=math.sqrt(max(0,1-u));r=b(t)
        if key=='M0':om=float(curve(min(x[-1],u)))*(r/c['ab_res_4b_mean'])**alpha
        else:
            j=np.searchsorted(bgrid,r)
            assert 0<j<len(bgrid)
            p=(r-bgrid[j-1])/(bgrid[j]-bgrid[j-1])
            om=np.interp(u,xx,tab.values[j-1]*(1-p)+p*tab.values[j])
        return [W*s*math.sin(y[1]),2*(om-nk+W*s*(.2+math.cos(y[1])))]
    def stop(t,y):return math.log(.90)-y[0]
    stop.terminal=True
    rows=[]
    for key in ['M0','M2']:
        for i,q in enumerate(angles):
            y0=np.array([np.log(c['e0']),np.radians(q[0])])
            sol=solve_ivp(fun,[0,T],y0,rtol=2.e-10,atol=2.e-12,method='DOP853',t_eval=np.linspace(0,T,501),events=stop,max_step=15.)
            assert sol.success
            t=sol.t;z=np.exp(sol.y[0]+.5j*sol.y[1]);disrupt=bool(len(sol.t_events[0]))
            eff=.1*(b(t)/c['ab_res_4b_mean'])**(.5*alpha)
            cl=ref.classify_evection_r4(t,z.real,z.imag,eff,sc,c['t_in'],c['t_res'],disrupted_flag=disrupt)
            np.savez_compressed(d/f'{key}_{i:02d}.npz',t=t,z=z,theta=sol.y[1],ab=b(t))
            rows.append(dict(phase=i,model=key,label=cl['outcome'],lock=cl['sustained_capture'],ever=cl['ever_captured'],peak=cl['e_max'],end=abs(z[-1]) if not disrupt else np.nan,last=t[-1],event=sol.t_events[0][0] if disrupt else np.nan))
        print(key,'completed',time.time()-st,flush=True)
    pd.DataFrame(rows).to_csv(d/'predictions.csv',index=False)
    Path('models.sha256').write_text(''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+str(p)+'\n' for p in sorted(d.iterdir())))
    print('sealed',time.time(),flush=True)
if __name__=='__main__':main()
