"""Pure monopole, same observations and exact relative input, no perturbers. Analytic f/g solution."""
from stateaudit import *
from kepler import solve,pi as Pi,mu as Mu,D
def cloud():
    ref=states.astype(D)-q[420,:2].astype(D).mean(axis=0)
    dt=(np.arange(5121,dtype=D)*D(H)/256)[:,None]
    z0=ref[None,:,:2];p0=ref[None,:,2:]
    radius=norm(z0);j0=z0[...,0]*p0[...,1]-z0[...,1]*p0[...,0]
    e0=norm(p0)**2/2-Mu/radius
    a0=-Mu/(2*e0);w=np.sqrt(Mu/a0**3)
    sn=(z0*p0).sum(axis=-1)/np.sqrt(Mu*a0);cs=1-radius/a0
    mean=np.remainder(w*dt+Pi,2*Pi)-Pi
    u=mean.copy()
    for it in range(12):
        sin=np.sin(u);cos=np.cos(u)
        err=u-cs*sin+sn*(1-cos)-mean
        if np.max(abs(err))<D('1e-17'):break
        u-=err/(1-cs*cos+sn*sin)
    assert max(abs(err).flat)<1e-14
    z1=(1-a0/radius*(1-cos))[...,None]*z0+((mean-u+sin)/w)[...,None]*p0
    r1=norm(z1)
    p1=(-(Mu*a0)**D('.5')*sin/(radius*r1))[...,None]*z0+(1-a0/r1*(1-cos))[...,None]*p0
    result=np.concatenate([z1,p1],axis=-1)
    assert np.array_equal(result[0],ref)
    e1=norm(p1)**2/2-Mu/r1;j1=z1[...,0]*p1[...,1]-z1[...,1]*p1[...,0]
    reverse=np.stack([solve(y,-D(H)*20)for y in result[-1]])
    scalar=np.stack([solve(y,D(H)*20)for y in ref])
    m=tab('kepler_checks',dict(row=np.arange(len(ref)),max_relative_energy=abs(e1/e0-1).max(axis=0).astype(float),max_relative_h=abs(j1/j0-1).max(axis=0).astype(float),reverse=norm((reverse-ref)/units).astype(float),scalar=norm((scalar-result[-1])/units).astype(float)))
    print('Kepler maxima',m.max().to_dict())
    assert m.max_relative_energy.max()<1e-11 and m.max_relative_h.max()<1e-11 and m.reverse.max()<1e-8 and m.scalar.max()<1e-8
    return {(0,j):result[:,j] for j in range(len(ref))}
if __name__=='__main__':cloud()
