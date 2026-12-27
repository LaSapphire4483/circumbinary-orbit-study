"""Rescore the sealed trajectory family, then replay each intervention leg for time quadrature."""
from shapes import *
from projection import series,harmonics
from scipy.integrate import simpson
STEPS=(48000,96000)
settings.update(quarter=(.5,.25))
clocks=['raw','persist','med','velocity']
def replay(lib,n,arm,filename):
    with np.load(filename) as z:
        p=z['states'][0].copy();kick(p,H)
        buf=np.full((n+3,4,4),np.nan);q=buf[1:-1];q[0]=p
        l,span=ticks(arm,n)
        rc=lib.run(q,n,H/n,matrix,weights,nodes,0,l,span)
        assert rc==0 and np.isnan(buf[[0,-1]]).all() and np.isfinite(q).all()
        assert np.array_equal(q[::n//3200],z['fine'])
        right=q[-1].copy();kick(right,H)
        assert np.array_equal(right,z['states'][1])
    return q
def coordinates(q):
    z,lp,a=orb(q[:,3]-.5*(q[:,0]+q[:,1]))
    E=abs(z)
    dx,dy=(q[:,1,:2]-q[:,0,:2]).T
    beta=np.arctan2(dy,dx)
    phase=lambda k:k*lp-2*beta-(k-2)*np.angle(z)
    phi=phase(10)
    h=np.hypot(dx,dy)/(2*a)
    coeff=series(E,h,10)
    scalar=mu/a*coeff*np.cos(phi)
    ids=np.arange(0,len(E),max(1,(len(E)-1)//16))
    err=max(abs(harmonics(E[k],h[k],10,1024,False)[0][-1]-coeff[k]) for k in ids)
    assert err<1.e-10
    wrap=lambda v:np.rad2deg(np.angle(np.exp(1j*v)))
    return scalar,dict(e1301=E[-1],a1301=a[-1],psi10_1301=wrap(phi[-1]),psi11_1301=wrap(phase(11)[-1]),coeff_err=err)
def work(q,baseline,n,arm,e):
    l,span=ticks(arm,n)
    a,b=baseline
    assert np.array_equal(a[:l+1],q[:l+1])
    y,x=coordinates(q)
    dt=slope(np.arange(span+1)/span,e)
    for label,v in [('work',y),('reference',b)]:
        f=dt*v[l:l+span+1]
        x[label]=simpson(f,dx=1./span)
        x[label+'_err']=abs(x[label]-simpson(f[::2],dx=2./span))
    x['converged']=max(x['work_err'],x['reference_err'])<1e-7
    return x
def contrasts(x):
    rows=[]
    for n in STEPS:
        z=x[x.n==n].set_index('key')
        for clock in clocks:
            def one(kind,p,q):
                a,b=z.loc[p],z.loc[q]
                cut=min(a.stop,b.stop)-{'persist':2,'med':1}.get(clock,0)
                obs=lambda v:v if v>=0 else np.nan
                status,edges=contrast(obs(b[clock]),obs(a[clock]),cut)
                rows.append(dict(n=n,clock=clock,family=kind,left=p,right=q,cut=cut,status=status,edges=edges,years=edges*H))
            for k in ARMS:
                for first,second in [('plus','cos'),('minus','cos'),('plus','minus')]:
                    one('shape',k+first,k+second)
            for profile_name in EPS:
                for k in ARMS:one('base',k+profile_name,'base')
                one('duration','h'+profile_name,'q'+profile_name)
    table=pd.DataFrame(rows)
    table.to_csv('part2/contrasts.csv',index=False)
    summary=[]
    for (a,b),g in table[table.family=='shape'].groupby(['left','right']):
        h=g[g.clock.isin(['raw','velocity','persist'])]
        sign=1 if ((h.edges>1)&h.status.isin(['observed','lower'])).all() else -1 if ((h.edges< -1)&h.status.isin(['observed','upper'])).all() else 0
        summary.append(dict(left=a,right=b,robust_sign=sign,censored=sum(h.status!='observed')))
    pd.DataFrame(summary).to_csv('part2/directions.csv',index=False)
def main():
    events=[];grows=[];energy=[]
    for n in STEPS:
        base=file_for('cos',1300,n,'base')
        lib=library('cos')
        b=replay(lib,n,'base',base)
        basic=coordinates(b)[0]
        row,g,_=load(base,lib)
        events.append(dict(key='base',**row))
        g.insert(0,'key','base');grows.append(g)
        with np.load(base) as z:q0=z['states']
        for k,(arm,w) in ARMS.items():
            for shape,e in EPS.items():
                key=k+shape
                lib=library(shape)
                source=file_for(shape,1300,n,arm)
                # All ramps retain 10 in full at the start edge and remove it by the next edge.
                row,g,_=load(source,lib)
                events.append(dict(key=key,**row))
                g.insert(0,'key',key);grows.append(g)
                with np.load(source) as z:
                    q=z['states']
                    assert np.array_equal(q[:,:3],q0[:len(q),:3])
                    assert len(z['dense'])==len(q)-1
                    for last,target in zip(z['dense'][:,-1].copy(),q[1:]):
                        kick(last,H)
                        assert np.array_equal(last,target)
                first=replay(lib,n,arm,source)
                stats=work(first,(b,basic),n,arm,e)
                energy.append(dict(key=key,n=n,epsilon=e,duration=w,angle1301=g.angle.iloc[0],**stats))
    x=pd.DataFrame(events);assert len(x)==14
    x.to_csv('part2/events.csv',index=False)
    y=pd.DataFrame(energy);y.to_csv('part2/first_leg.csv',index=False)
    pd.concat(grows).to_csv('part2/segments.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    contrasts(x)
    print('Validated records',len(x),'replayed',len(energy)+2,'quadrature flags',sum(~y.converged))
    print('Max massive relative changes and angle increment',x.dE.max(),x.dL.max(),x.max_step_rad.max())
    print('Max quadrature errors',y.work_err.max(),y.reference_err.max(),y.coeff_err.max())
if __name__=='__main__':main()
