"""Closed-form weights, independently tested by linear combinations of the actual columns."""
from run import *
import analyze as a
def run():
    a.jobs={r.run:r for r in read('runs.csv').itertuples()}
    rows1=[];tol=.02
    for job in tasks:
        z=a.load(job);tag=job['id'];s=specs[tag];alpha=float.fromhex(s.alpha_hex)
        _,n,t,_=starts21[tag]
        for key in ['1740','late','1730','full']:
            sl=a.W[key]
            if sl.stop>len(z):continue
            m=(z[sl,1:5]/units).transpose(0,2,1)
            u=(m@t).ravel();v=(m@n).ravel()
            c=norm(u);d=norm(v)
            if min(c,d)<=1e-12:continue
            R=c/d;lowest=norm(u/c+v/d)/2
            def check(x):
                b=np.sqrt(1-x*x);return norm(b*u+x*v)/(b*c+x*d)
            def invert(q):return R/np.hypot(R,np.exp(q))
            middle=invert(0.)
            err=abs(check(middle)-lowest)
            lo=hi=np.nan
            if lowest<=tol:
                width=2*np.arctanh(np.sqrt((tol**2-lowest**2)/(1-lowest**2)))
                lo,hi=invert(width),invert(-width)
                assert lo<=middle<=hi
                err=max(err,abs(check(lo)-tol),abs(check(hi)-tol))
            rho=check(alpha)
            assert (rho<=tol)==(lo<=alpha<=hi)
            rows1.append(dict(id=tag,center=s.center,phase=s.phase,n=int(job['n']),arm=job['arm'],window=key,alpha=alpha,rho=rho,s=lowest,
                              R=R,alpha_equal=middle,ratio=middle/alpha,lo=lo,hi=hi,achievable=lowest<=tol,in_band=rho<=tol,err=err))
    x=save('supplement/weights',rows1)
    assert x.err.max()<1e-8
    print('Worst reconstruction',x.err.max())
    print(x[(x.n==128000)&x.window.isin(['late','1740'])].groupby(['window','in_band','achievable']).size())
    print(x[(x.n==128000)&(x.center==3)&(x.phase=='ref')&(x.window=='late')][['arm','alpha','rho','s','ratio','lo','hi']].to_string(index=False))
if __name__=='__main__':run()
