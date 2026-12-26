"""Secondary check of P4 only, not a primary test. WHFast with Jacobi states.
Star pair then massless reference and two tracers per simulation, massive companion last."""
from run import *
import rebound
assert rebound.__version__=='4.4.10'
def test(n,lag):
    begin=time.time()
    limit=float(Path('run.log').read_text().splitlines()[0].split()[1])+720
    if begin>limit-90:return
    print('start WH',n,begin,flush=True)
    p=init(False); ref=grow(p)
    fac=np.exp(.5*H/cal['tau_ab_4b_cal']); scale=np.array([fac,fac,fac**-.5,fac**-.5])
    s=rebound.Simulation();s.G=mu
    ids=[0,1,3]+list(np.where(period==lag)[0]+6)+[2]
    for j,m in zip(ids,[.5,.5,0,0,0,.03]):
        x,y,u,v=p[j]; s.add(x=x,y=y,vx=u,vy=v,m=m)
    s.integrator='whfast';s.dt=H/n;s.ri_whfast.safe_mode=0;s.ri_whfast.corrector=11
    log=np.full((1500,4),np.nan);states=[p[ids].copy()]
    def kick():p[:2]=(p[:2]-p[:2].mean(axis=0))*scale+p[:2].mean(axis=0)
    pt=list(s.particles)
    for i in range(1500):
        if time.time()>limit-5:print('timeout');return
        kick()
        for j,u in zip(ids,pt):
            u.x,u.y,u.vx,u.vy=p[j]
        s.ri_whfast.recalculate_coordinates_this_timestep=1
        s.steps(n);s.synchronize()
        for j,u in zip(ids,pt):p[j]=u.x,u.y,u.vx,u.vy
        kick()
        if not np.isfinite(p).all():raise ValueError('invalid orbit')
        g=grow(p); flag=((i+1)%period==0)&(period==lag)
        assert np.all(g>0)
        log[i,flag]=np.log(g[flag]/ref[flag])
        p[6:][flag]=p[3]+(p[6:][flag]-p[3])*(eps[flag]/g[flag])[:,None]
        ref[flag]=grow(p)[flag]
        states.append(p[ids].copy())
        if (i+1)%300==0:print(n,i+1,round(time.time()-begin,1),flush=True)
    np.savez_compressed(d/f'wh{n}_{lag}.npz',states=states,loggrowth=log,t=H*np.arange(1501),status='finished',elapsed=time.time()-begin)
    print('complete',n,time.time(),flush=True)
if __name__=='__main__':test(int(sys.argv[1]),int(sys.argv[2]))
