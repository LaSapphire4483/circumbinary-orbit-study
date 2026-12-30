"""Registered integrable reference. Use relative canonical state as position and velocity in an isolated monopole. Adapted from Stage 16."""
from orbit import *
D=np.longdouble
pi=np.arccos(D(-1));mu=4*pi*pi
def energy(z):
    r=np.linalg.norm(z[:2]);return (z[2:]@z[2:])/2-mu/r
def angular(z):return z[0]*z[3]-z[1]*z[2]
def solve(z,t):
    x=z[:2];v=z[2:];r=np.linalg.norm(x)
    a=-mu/(2*energy(z));w=np.sqrt(mu/a**3)
    sn=x@v/(w*a*a);cs=1-r/a
    assert cs*cs+sn*sn<1
    m=np.remainder(w*t+pi,2*pi)-pi
    u=m
    # Delta M = Delta E - e cos(E0) sin(Delta E) + e sin(E0) (1-cos(Delta E))
    for j in range(14):
        sc=np.sin(u);dd=1-np.cos(u)
        u-=(u-cs*sc+sn*dd-m)/(1-cs*np.cos(u)+sn*sc)
    sc=np.sin(u);dd=1-np.cos(u)
    assert abs(u-cs*sc+sn*dd-m)<1e-14
    x1=(1-a/r*dd)*x + ((m-u+sc)/w)*v
    r1=np.linalg.norm(x1)
    v1= -np.sqrt(mu*a)*sc/(r*r1)*x + (1-a/r1*dd)*v
    return np.r_[x1,v1]

def clouds():
    # 4 unperturbed and 64 signed starts at 1720
    positions=np.vstack([np.fromfile('inputs/starts.bin','<f8').reshape(-1,4)[:4],np.fromfile('inputs/perturbed.bin','<f8').reshape(-1,4)])
    cm=q[1720-1300,:2].astype(D).mean(axis=0)
    y=positions.astype(D)-cm
    stats=[];curves=[]
    for j in range(21):
        dt=D(H)*j
        end=np.stack([solve(v,dt)for v in y]) if j else y
        de=max(abs((energy(v)-energy(z))/energy(z)) for z,v in zip(y,end))
        dh=max(abs((angular(v)-angular(z))/angular(z)) for z,v in zip(y,end))
        dr=max(np.linalg.norm((solve(v,-dt)-z)/units) for z,v in zip(y,end))
        stats.append(dict(t=1720+j,dE=float(de),dh=float(dh),reverse=float(dr)))
        curves.append(end)
    df=tab('kepler_test',stats)
    assert df[['dE','dh']].max().max()<1.e-11 and df.reverse.max()<1.e-8
    return np.stack(curves,axis=1)
