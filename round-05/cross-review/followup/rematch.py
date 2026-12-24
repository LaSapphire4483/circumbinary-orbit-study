"""Run with REBOUND 5.2.5. Test both starts with Neon's short-window convention."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path('../inputs/round-05/neon/src').resolve()))
import run_stageB_discriminating as B
from common_r4 import _measure_short_period_mean_state
import numpy as np,pandas as pd
from scipy.optimize import least_squares
from multiprocessing import Pool
b=.099606
a=.30943056675948644
def job(e):
    assert B.rebound.__version__=='5.2.5'
    r,v,st=B.solve_mean_matched_planet_state(b,a,e,0.,0.,0.,whfast_dt=.000125)
    u=np.array([r[0],v[0],v[1]])
    def F(x):
        z=_measure_short_period_mean_state(b,np.array([x[0],0.,0.]),np.array([x[1],x[2],0.]),0.,whfast_dt=.000125)
        return np.array([z['a_g']/a-1,z['ex_free']-e,z['ey_free']])
    orig=B._measure_surface_point(('I2_aout4p3_A6_e050',4.3,a,b,e,.7148417274924248,False))
    x=pd.read_csv('data/same_grid.csv').query('b==@b and e_target==@e and not ias').iloc[0]
    rows=[]
    for start,ic in [('Neon',u),('Codex',np.array([x.x,x.vx,x.vy]))]:
        tries=[('as_is',ic)]
        if e==.225:
            # Try to improve both local roots with the same code and step.
            ans=least_squares(F,ic,diff_step=2e-7,xtol=1e-12,ftol=1e-12,gtol=1e-10,max_nfev=28)
            tries.append(('refit',ans.x))
        for label,uu in tries:
            ff=F(uu)
            rows.append(dict(seed=start,fit=label,e=e,x=uu[0],vx=uu[1],vy=uu[2],rel_a=ff[0],err_e=np.linalg.norm(ff[1:]),same_tol=max(abs(ff[0]),np.linalg.norm(ff[1:]))<5e-5,neon_replay=orig['w_4b']))
    return rows
if __name__=='__main__':
    with Pool(4) as pool:rows=pool.map(job,[.125,.15,.175,.20,.225])
    z=pd.DataFrame(sum(rows,[]));z.to_csv('data/states.csv',index=False);print(z.to_string(index=False))
