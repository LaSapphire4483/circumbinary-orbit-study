from diagnostic import *
from scipy.optimize import minimize_scalar
def check(s):
    ab,e,dt,x,vx,vy=s
    sim=rebound.Simulation();sim.G=mu
    sim.add(m=.5);sim.add(m=.5,a=ab);sim.move_to_com()
    sim.add(m=0,x=x,vx=vx,vy=vy);sim.integrator='ias15'
    p=sim.particles[2]
    ts=np.arange(0,96,.008)
    data=np.empty((len(ts),4))
    for i,t in enumerate(ts):
        sim.integrate(t)
        data[i]=p.x,p.y,p.vx,p.vy
    X,Y,VX,VY=data.T
    h=(X*VY-Y*VX)/mu
    r=np.hypot(X,Y); z=(VY-1j*VX)*h-(X+1j*Y)/r
    rate=measure(ts,r,z)[2]
    opt=minimize_scalar(lambda w:-abs(avg(z*np.exp(-1j*w*ts))),bounds=(rate-.025,rate+.025),method='bounded',options={'xatol':1e-12})
    return [ab,e,dt,x,vx,vy,rate,opt.x,-opt.fun,avg(r)/(1+.5*opt.fun**2)]
if __name__=='__main__':
    tasks=[]
    for f in ['orbits','sensitivity']:
        for row in csv.DictReader(open(f+'.csv')):
            if float(row['dt'])<.0001 and float(row['e']) in [.175,.2] and float(row['root_resid'])<5e-5:
                tasks.append([float(row.get(k,'0')) for k in ['ab','e','dt','x','vx','vy']])
    with Pool(4) as pool: ans=pool.map(check,tasks)
    with open('cross.csv','w') as f:
        out=csv.writer(f);out.writerow('ab,e,seed_dt,x,vx,vy,ias_rate,peak_rate,long_e,long_ag'.split(','));out.writerows(ans)
    for x in ans: print(x)
