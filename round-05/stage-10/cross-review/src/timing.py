"""Postprocess main+extra runs without modifying either integration."""
from score import *
from extra import extras
settings.update(extras)

def short_at(q):
    planet=q[:,3]-q[:,:2].mean(axis=1)
    z,lp,a=orb(planet)
    peri=np.angle(z)
    lb=np.arctan2(*(q[:,1,:2]-q[:,0,:2]).T[::-1])
    pr=[k*lp-(k-2)*peri-2*lb for k in [10,11]]
    return abs(z),a,*[np.rad2deg(np.angle(np.exp(1j*angle))) for angle in pr]
def local_read(file,base,lib):
    with np.load(file) as z:
        s=z['states'];fine=z['fine'];arm=str(z['name']);n=int(z['n'])
        assert len(fine)==3201
        assert np.array_equal(s[:,:3],base[:len(s),:3])
        assert np.array_equal(s[0],base[0])
        # Last dense state of each gravitational leg precedes its right half-kick.
        samples=z['dense']
        assert samples.shape==(len(s)-1,64,4,4)
        for p,goal in zip(samples[:,-1].copy(),s[1:]):
            kick(p,H);assert np.array_equal(p,goal)
        np.testing.assert_array_equal(samples[0],fine[50::50])
        m,w=settings[arm]
        t=0 if m is None else m-.5*w
        tick=round(t*3200)
        assert abs(tick-3200*t)<1e-8
        pre=fine[tick] if tick not in [0,3200] else s[int(tick==3200)]
        post=vcorr(lib,pre,[float(w==0 and m is not None)])
        jump=np.linalg.norm(post[3,2:]-pre[3,2:])
        dv=jump/np.linalg.norm(pre[3,2:]-pre[:2,2:].mean(axis=0))
        dtheta=np.rad2deg(np.angle(np.exp(1j*np.diff(angle(np.array([pre,post])))[0])))
        e,a,p10,p11=short_at(fine)
        el,al,p10l,p11l=short_at(s)
        _,d=outer(np.concatenate([archive(9)[:1300],s]))
        if m is not None:
            start_fraction=removed(t,arm)
            assert start_fraction==(0 if w else 1)
        epoch=np.array([removed(x/3200,arm) for x in range(3201)])
        row=dict(arm=arm,n=n,onset=t if m is not None else np.nan,m=m,w=w if m is not None else np.nan,
             width_yr=w*H if m is not None else np.nan,velocity_jump=jump,relative_jump=dv,angle_jump=dtheta,
             e_start=e[tick],psi10_start=p10[tick],psi11_start=p11[tick],
             e1301=el[1],a1301=al[1],outer1301=d[1301],psi10_end=p10l[1],psi11_end=p11l[1],
             planet_delta1301=np.linalg.norm(s[1,3,:2]-base[1,3,:2]))
        return row,pd.DataFrame(dict(arm=arm,n=n,elapsed_H=np.arange(3201)/3200,removed=epoch,e=e,a=a,
                   psi10=p10,psi11=p11,theta_deg=np.rad2deg(np.angle(np.exp(1j*angle(fine))))))

def contrasts(x):
    rows=[];terms=[]
    for n in sorted(x.n.unique()):
        g=x[x.n==n].set_index('arm')
        for clock in ['raw','persist','med','velocity']:
            def contrast_at(left,right):
                stop=g.loc[[left,right],'stop'].min()-dict(persist=2,med=1).get(clock,0)
                a,b=g.loc[[left,right],clock]
                if not (0<=a<=stop and 0<=b<=stop):
                    status='upper' if 0<=a<=stop else 'lower' if 0<=b<=stop else 'unknown'
                    return stop,status,(a-stop if status=='upper' else stop-b if status=='lower' else np.nan)
                return stop,'observed',a-b
            for left,right in ([(arm,'base') for arm in settings if arm!='base']+
                 [('step50','step0'),('full','step50'),('full','step0'),('full','ramp50'),
                  ('ramp25','step25'),('ramp50','step50'),('ramp75','step75')]+[(a,'step50') for a in extras]):
                stop,kind,d=contrast_at(left,right)
                rows.append(dict(n=n,clock=clock,left=left,right=right,cut=stop,kind=kind,edges=d,years=H*d))
            triple=[contrast_at(*a) for a in [('step50','step0'),('full','step50'),('full','step0')]]
            # Keep the direct total even if the common intermediate is censored.
            J,W,D=[a[2] for a in triple]
            if all(a[1]=='observed' for a in triple):assert J+W==D
            terms.append(dict(n=n,clock=clock,step0=g.at['step0',clock],step50=g.at['step50',clock],
                full=g.at['full',clock],J_kind=triple[0][1],J=J,W_kind=triple[1][1],W=W,total_kind=triple[2][1],total=D,
                J_years=H*J,W_years=H*W,total_years=H*D))
    return pd.DataFrame(rows),pd.DataFrame(terms)
def timing():
    lib=libopen()
    rows=[];segments=[];switch=[];early=[]
    for n in [32000,64000]:
        base=np.load(path(1300,n,'base'))['states']
        for a in settings:
            f=path(1300,n,a)
            r,g,_=load(f,lib)
            rows.append(r);segments.append(g)
            u,v=local_read(f,base,lib)
            switch.append(u);early.append(v)
    x=pd.DataFrame(rows)
    assert len(x)==26
    x.to_csv('part2/events.csv',index=False)
    c,t=contrasts(x)
    c.to_csv('part2/paired.csv',index=False)
    t.to_csv('part2/decomposition.csv',index=False)
    pd.DataFrame(switch).to_csv('part2/switch.csv',index=False)
    for key,data in [('segments',segments),('first',early)]:
        pd.concat(data).to_csv('part2/'+key+'.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    print(x[['arm','n','stop','raw','persist','med','velocity','direction','returns','peak_e']].to_string(index=False))
    print(x[['dE','dL','max_step_rad']].max())
    print(t.round(3).to_string(index=False))
if __name__=='__main__':timing()
