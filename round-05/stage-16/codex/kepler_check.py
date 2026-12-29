"""Unregistered illustration after scoring. No stellar or companion perturbation here.
Use the same barycentric canonical state as a Keplerian position and velocity.
This is a scale check only. It is not the same Hamiltonian or a removal control.
"""
from perturb import *
from observe import tab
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
def check():
    bg=np.fromfile(Z/'anchors.bin',dtype='<f8',count=24).reshape(3,4,2)[:,:,0].astype(D)
    cm=.5*(bg[0]+bg[1])
    rows=[]
    for arm in 'YD':
        for pwr in [7,8]:
            inputs=np.vstack([initial(arm,pwr),read(arm)[1]]).astype(D)-cm
            for j in range(21):
                dt=D(H)*j
                final=np.stack([solve(v,dt) for v in inputs])
                de=max(abs((energy(y)-energy(x))/energy(x)) for x,y in zip(inputs,final))
                dh=max(abs((angular(y)-angular(x))/angular(x)) for x,y in zip(inputs,final))
                dr=max(np.linalg.norm((solve(y,-dt)-x)/units)for x,y in zip(inputs,final))
                for i,name in [(0,'position'),(2,'momentum')]:
                    def length(s):return np.linalg.norm((s[i]-s[i+1])/units)
                    mx=np.linalg.norm(((final[i]+final[i+1])/2-final[-1])/units)
                    rows.append(dict(arm=arm,direction=name,power=pwr,t=j+1500,gain=float(length(final)/length(inputs)),
                     midpoint=float(2*mx/length(final)),dE=float(de),dh=float(dh),reverse=float(dr)))
    f=tab('kepler_extra',rows)
    print(f[['dE','dh','reverse']].max())
    assert f[['dE','dh']].max().max()<1.e-11 and f.reverse.max()<1.e-8
    print(f.query('t==1520')[['arm','direction','power','gain','midpoint']].to_string(index=False))
if __name__=='__main__':check()
