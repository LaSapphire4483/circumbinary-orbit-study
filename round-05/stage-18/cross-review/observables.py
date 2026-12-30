"""Post-seal verification of guards, branch choice and observables, both solvers."""
from responses import *
def main():
    b=background(1720,20,256);time=1720+np.arange(len(b))/256
    cm=b[:,:2].mean(axis=1);sep=norm(b[:,1,:2]-b[:,0,:2])
    guards=[];angles=[];params=[];checks=[]
    for team,n in product('CN',grids):
        tr=rawtr(team,n);ob={}
        for r in plan[plan.n==n].itertuples():
            i=r.offset//32;x=tr[i];phys=physical(x,b,'Y',time)
            assert np.isfinite(phys).all()
            vals=[]
            for label,u in [('canonical',x),('velocity',phys)]:
                e,w,M,a,h=el(u-cm,mu);rho=sep/(2*a)
                assert a.min()>0 and a.max()<5 and h.min()>0 and rho.max()<=.21 and e.max()<=.44
                guards.append(dict(team=team,id=r.id,quantity=label,min_a=a.min(),max_a=a.max(),max_e=e.max(),min_h=h.min(),max_rho=rho.max(),n_states=len(x)))
                rawang=obs(u,b)[0];vals.append(np.unwrap(rawang))
                if label=='canonical':primary=(a,e*np.exp(1j*w),w+M)
                if r.direction!='base':continue
                t,old=trace(r.seed,r.source,1720,x[::256])
                orig=old[int(label=='velocity')][-21:]
                for points in [1,64,256]:
                    stride=256//points
                    dev=unwrap(rawang[::stride],orig[0])
                    assert np.max(abs(dev[::points]-orig))<1e-8 and np.max(abs(dev))<180
                    angles.append(dict(team=team,id=r.id,quantity=label,points=points,last=dev[-1],peak=abs(dev).max(),at=time[::stride][abs(dev).argmax()],crossings=0,limit=1740))
            ob[i]=primary+tuple(vals)
            if r.direction=='base':
                for k in (0,10,15,20):
                    ix=256*k;y=x[ix]-cm[ix];d=b[ix,1,:2]-b[ix,0,:2]
                    def field(r0,s):return grad(r0,sep[ix],np.arctan2(d[1],d[0]),11,s)
                    v1,g1=field(y,'C');v2,g2=field(y,'N')
                    row=dict(team=team,id=r.id,edge=1720+k,rel=norm(g1-g2)/norm(g1),potential_diff=abs(v1-v2))
                    for s,g in [('C',g1),('N',g2)]:
                        def val(u):return field(y+u,s)[0]
                        di=np.diag(scale)*2e-6
                        deriv=np.array([(val(-2*u)-8*val(-u)+8*val(u)-val(2*u))/(12*u.max())for u in di])
                        row[s+'_FD']=norm(np.r_[deriv[2:],-deriv[:2]]-g)/norm(g)
                    checks.append(row)
        for r in pairs.itertuples():
            i,j=r.plus//32,r.minus//32
            da,de,dl,c,v=[u-w for u,w in zip(ob[i],ob[j])]
            def arc(z):return np.rad2deg(z-2*np.pi*np.rint(z[0]/(2*np.pi)))
            dx=tr[i]-tr[j]
            def edges(u):return np.r_[u[::256],rms(u[1:])]
            params.append(pd.DataFrame(dict(team=team,n=n,center=r.center,seed=r.seed,source=r.source,direction=r.direction,power=r.power,t=np.r_[time[::256].astype(int),0],
                         dr=edges(norm(dx[:,:2])),dp=edges(norm(dx[:,2:])),da=edges(da),dex=edges(de.real),dey=edges(de.imag),devec=edges(abs(de)),longitude=edges(np.rad2deg(np.angle(np.exp(1j*dl)))),canonical=edges(arc(c)),velocity=edges(arc(v)))))
    a=write('guards',guards);c=write('history',angles);w=write('gradients',checks)
    print(a.agg(dict(max_e='max',max_rho='max',min_a='min',max_a='max',min_h='min')))
    print(c.groupby(['quantity','points']).peak.max());print(w[['rel','C_FD','N_FD']].max())
    print(len(write('orbital',pd.concat(params,ignore_index=True))))
if __name__=='__main__':main()
