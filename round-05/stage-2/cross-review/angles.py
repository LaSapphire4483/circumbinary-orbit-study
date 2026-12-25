"""Exploratory trajectory reconstruction. Only reuse the saved Codex primary starts at each kick.
Integrate across individual blocks. No trajectory or scoring in the two archives is changed."""
from pathlib import Path
import os,sys,json,numpy as np,pandas as pd
from multiprocessing import Pool
from scipy.ndimage import gaussian_filter1d
v=Path(os.getenv('CODEX','../private-stage2'))/'V1'
sys.path.insert(0,str(v.resolve()))
from orbit import simcart,kick,vec,cart
from direct import rates
c=json.loads((v/'models/cal.json').read_text())
def unwrap(a):
    return np.unwrap(np.angle(a))
def low(a,scale):
    return gaussian_filter1d(a,scale,mode='nearest')
def run(i):
    raw=np.load(v/f'direct/{i:02d}_125.npz')
    q=raw['q']; t=raw['t'];h=.000125;T=c['t_end']; rows=[];errs=[]
    for j in range(np.searchsorted(t,19000.),1500):
        m=round((j+1)*T/(h*1500))-round(j*T/(h*1500))
        s=simcart(q[j],h);s.ri_whfast.corrector=11;s.ri_whfast.keep_unsynchronized=1
        delta=h*m/(2*c['tau_ab_4b_cal']);kick(s,delta)
        n=0
        while n+80<m:
            s.steps(80);s.synchronize();n+=80
            rows.append((t[j]+h*n,cart(s)))
        s.steps(m-n);s.synchronize();kick(s,delta)
        errs.append(np.abs(cart(s)-q[j+1]).max())
    print('endpoints',i,np.max(errs),flush=True)
    time=np.array([r[0] for r in rows]);u=np.stack([r[1] for r in rows])
    p=u[:,2]-u[:,:2].mean(axis=1);b=u[:,1]-u[:,0]
    l=unwrap(p[:,0]+1j*p[:,1]);lb=unwrap(b[:,0]+1j*b[:,1])
    # Recover integer turns for the binary across gaps longer than half an orbit.
    # Binary mean motion near 208 rad/yr, residual angular increment always < pi.
    lb=unwrap((b[:,0]+1j*b[:,1])*np.exp(-208j*time))+208*time
    evec=vec(p);_,z,_=rates(u)
    result=[]
    for scale in [12,25]:
        def detrend(a,rate):
            return low(a-rate*time,scale)+rate*time
        psi=11*detrend(l,38)-2*detrend(lb,208)-9*unwrap(low(evec,scale))
        theta=2*unwrap(low(z,scale))
        mask=(time>19010)&(time<23240)
        a=pd.DataFrame(dict(yr=time[mask][::10],psi=psi[mask][::10]/(2*np.pi),theta=theta[mask][::10]/(2*np.pi)))
        a[['psi','theta']]-=a[['psi','theta']].iloc[0].copy()
        a.to_csv(f'angles_{i}_{scale}.csv',index=False)
        for y in range(19100,23101,100):
            d=a[(a.yr>=y)&(a.yr<y+100)]
            result.append(dict(phase=i,sigma=scale/100,start=y,psi_net=d.psi.iloc[-1]-d.psi.iloc[0],psi_range=np.ptp(d.psi.values),theta_net=d.theta.iloc[-1]-d.theta.iloc[0],theta_range=np.ptp(d.theta.values),max_err=max(errs)))
    return result
if __name__=='__main__':
    with Pool(3) as pool:
        a=pd.DataFrame(sum(pool.map(run,[0,7,15]),[]))
    a.to_csv('windows.csv',index=False)
    print(a.groupby(['phase','sigma'])[['psi_range','theta_range']].min())
