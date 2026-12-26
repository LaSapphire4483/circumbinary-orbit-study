"""Post-exchange, two-body control only. Save the solver's step count directly."""
from pathlib import Path
import numpy as np, pandas as pd, json, rebound
import sys
rt = "--roundtrip" in sys.argv
suffix = "_rt" if rt else ""
here=Path(__file__).resolve().parent
c=json.loads((here/'../codex/inputs/v1_calibration.json').read_text())
T=c['t_end']; H=T/1500; mu=4*np.pi**2; A=c['a_p_res']; V=(mu/A)**.5
x=pd.read_csv(here/'../../stage-2/neon/data/v1_16phase_initial_states.csv',float_precision='round_trip' if rt else None).query('phase_idx==7')[['p_rel_x','p_rel_y','p_rel_vx','p_rel_vy']].values[0]
dt=.000125
print(rebound.__version__,x,A)
sim=rebound.Simulation()
sim.G=mu
sim.add(m=1.)
sim.add(x=x[0],y=x[1],vx=x[2],vy=x[3])
def bind():
    sim.integrator='whfast'
    sim.integrator.safe_mode=0
    sim.integrator.corrector=11
    sim.dt=dt
bind()
vs=[sim.add_variation() for k in [6,30]]
for v in vs: v.particles[1].x=A
bind()
log=[0.,0.]
rows=[]
for k in range(1,1501):
    sim.integrate(k*H,exact_finish_time=0)
    if k%6: continue
    this=[k,sim.steps_done,sim.t]
    for j,r in enumerate([6,30]):
        p=vs[j].particles[1]
        n=float(np.linalg.norm([p.x/A,p.y/A,p.vx/V,p.vy/V]))
        import math
        this.append(log[j]+math.log(n))
        if k%r==0:
            log[j]=this[-1]
            p.x/=n
            p.y/=n
            p.vx/=n
            p.vy/=n
    rows.append(this)
    bind()
out=pd.DataFrame(rows,columns=['segment','steps_done','recorded','L6','L30'])
out.to_csv(here/f'counted{suffix}.csv',index=False)
print(out.loc[out.segment.isin([390,774,780,1224,1230,1500])])
