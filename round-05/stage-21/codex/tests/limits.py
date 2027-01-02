"""Additional checks on every new osculating state and direction."""
from run import *
def analytic(p):
    initial=p[0];epochs=np.arange(1,257)/256
    columns=[two_body(initial,epochs)]
    for d in p[1:]:
        columns.append(two_body(initial+1e-23j*d,epochs).imag/1e-23)
    return np.stack(columns,axis=1)
def summarize():
    checks=[];local=[];info=[];bg=anchors[0].copy()
    for tag in specs:
        p=first(tag)
        def compute(u,frac):
            s=p.copy();s[0]=u;out=np.empty_like(s)
            assert L.sample(address(s),address(bg),2,frac,address(out))==0
            return out/units
        for k in [0,1,4,8,16,24,32]:
            ratio=k/32.;x=p[0].copy();v=compute(x,ratio)
            jac=v[1:5].T;errors=[]
            for h in (3.e-5,3.e-6,3.e-7):
                def col(dx):
                    return sum(f*compute(x+q*h*dx,ratio)[0]for f,q in [(-1,2),(8,1),(-8,-1),(1,-2)])/(12*h)
                f=np.stack([col(a)for a in np.diag(units)],1)
                errors.append(np.linalg.norm(f-jac)/np.linalg.norm(jac))
            sym=np.kron([[0.,1.],[-1.,0.]],np.eye(2))
            local.append(dict(id=tag,lam=ratio,wide=errors[0],mid=errors[1],tight=errors[2],best=min(errors),
                              hamiltonian=np.linalg.norm(jac.T@sym+sym@jac),push=norm(jac@starts21[tag][3]-v[-1])))
        z=p.copy();z[0]-=cm;truth=analytic(z)
        for n in (96000,128000):
            x=z.copy();dense,_=segment(x,blocks(0),n,'K',1720,256)
            def comp(k):
                A=((dense-truth)/units)[:,k].reshape(256,-1)
                T=(truth/units)[:,k].reshape(256,-1)
                return (norm(A)/norm(T)).max()
            e,l=elements(dense[:,0]);e0,l0=elements(z[:1])
            checks.append(dict(id=tag,n=n,state=comp(0),matrix=comp(slice(1,5)),direct=comp(5),max_dE=abs(e-e0[0]).max(),max_dL=abs(l-l0[0]).max()))
    k=save('tests/kepler',checks);j=save('tests/jacobian',local)
    assert k.matrix.max()<1e-7 and j.best.max()<1e-6
    print('Kepler',k[['state','matrix','direct','max_dE','max_dL']].max().to_dict())
    print('Jacobian',j[['best','hamiltonian','push']].max().to_dict())
    for n in [96000,128000]:
        u=(np.arange(n)[:,None]+C)/n
        f=.5*(1-np.cos(np.pi*np.clip((u-.45)/.1,0.,1.)))
        y0=np.r_[f.ravel(),np.ones(f.size)];y1=np.r_[np.zeros(f.size),f.ravel()]
        info.append(dict(n=n,stages=len(y0),sumerr=abs(y0-((y0-y1)+y1)).max(),
                    early_area=10.,late_area=9.5,full_area=19.5))
    assert save('tests/ramp',info).sumerr.max()<1.e-15
if __name__=='__main__':summarize()
