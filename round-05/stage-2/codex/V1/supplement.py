"""Exploratory post-prediction IAS15 spot check at phase 0 using the same physical start.
Run after space opens on one of four cores. Exclude from primary M4 count."""
import time,numpy as np, json
from orbit import simcart, cart
from direct import rates
from pathlib import Path
import rebound
assert rebound.__version__=='4.4.10'
deadline=int(Path('start.utc').read_text())+1080
start=time.time()
assert deadline-start>90
c=json.loads(Path('models/cal.json').read_text())
ic=np.load('models/starts.npy')[0]
s=simcart(ic,.000125,ias=True);s.ri_ias15.epsilon=1.e-9
T=c['t_end'];h=T/1500
stretch=np.exp(.5*h/c['tau_ab_4b_cal']);scale=np.array([stretch,stretch,stretch**(-.5),stretch**(-.5)])
def update():
    pair=cart(s)[:2]
    center=pair.mean(axis=0)
    for i in range(2):
        pt=s.particles[i]
        pt.x,pt.y,pt.vx,pt.vy=center+scale*(pair[i]-center)
q=[cart(s)];ts=[0.]
status='finished'
for j in range(1,1501):
    if time.time()>deadline-10:
        status='timeout';break
    update();s.integrate(j*h,exact_finish_time=1);update()
    ts.append(s.t);q.append(cart(s))
    if j%3==0:
        b,z,a=rates(np.array([q[-1]]))
        if abs(z[0])>=.9 or a[0]<=0 or a[0]>5*c['a_p_res'] or a[0]*(1-abs(z[0]))<1.2*b[0]:
            status='disrupted';break
    if j%250==0: print(j,'of 1500',round(time.time()-start,1),flush=True)
np.savez_compressed('direct/00_IAS15.npz',t=ts,q=q,idx=0,status=status,cost=time.time()-start)
print('supplement complete',time.time(),flush=True)
