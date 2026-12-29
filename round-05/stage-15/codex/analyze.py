"""Analysis of short windows, dense returns, censored first passages and cross-grid differences."""
from measure import *
def boxcar(y,m,num):
    h=int(np.floor(.5*num*P0*m/H));w=2*h+1
    if w==1:return y,h
    sums=np.r_[np.longdouble(0.),np.cumsum(y,dtype=np.longdouble)]
    return np.asarray((sums[w:]-sums[:-w])/w,float),h
def slope(t,y):
    x=(t-t.mean())*H
    return np.dot(x,y-y.mean())/np.dot(x,x)
def phase_holdout(arm,n,t,d,b,peri,ell,m):
    avg,h=boxcar(d,m,5)
    ix=np.arange(h,len(t)-h)
    M=(ell-peri)[ix]
    dx,dy=(b[:,1,:2]-b[:,0,:2]).T
    syn=2*(np.arctan2(dy,dx)[ix]-ell[ix])
    y=d[ix]-avg
    split=((ix-1)//m)%2
    def harmonics(v):return np.stack([f(x)for x in v for f in (np.cos,np.sin)],axis=1)
    om=harmonics([M,2*M,3*M]);ab=harmonics([syn-M,syn,syn+M])
    for label,z in [('planet',om),('binary',ab),('combined',np.column_stack((om,ab)))]:
        Z=np.column_stack([np.ones(len(z)),z])
        pred=np.zeros_like(y)
        scores=[]
        for f in [0,1]:
            test=split==f
            coef=np.linalg.lstsq(Z[~test],y[~test],rcond=None)[0]
            pred[test]=Z[test]@coef
            scores.append(1.-np.sum((y[test]-pred[test])**2)/np.sum((y[test]-y[~test].mean())**2))
        yield dict(arm=arm,n=n,model=label,points=len(y),raw_rms_deg=np.sqrt(np.mean(y**2)),
             residual_rms_deg=np.sqrt(np.mean((y-pred)**2)),heldout_R2=1-np.mean((y-pred)**2)/np.var(y),
             first_fold=scores[0],second_fold=scores[1])
def timing(clocks):
    table=[];pairs=[]
    def effect(tt,cut,coeff):
        missing=[w for t,w in zip(tt,coeff) if w and not 0<=t<=cut]
        if not missing:op='='
        elif max(missing)<0:op='<'
        elif min(missing)>0:op='>'
        else:return '?',np.nan
        return op,int(sum(w*(t if 0<=t<=cut else cut) for w,t in zip(coeff,tt)))
    for k in ('raw','velocity','median','persistent'):
        for n in ns:
            u=clocks[(clocks.method==k)&(clocks.n==n)].set_index('arm').loc[arms]
            for label,cut in [('common14',min(u.cut)),('known_FX',min(u.cut.iloc[2:]))]:
                for name,coeff in [('X-F',[-1,1,0,0]),('Y-F',[-1,0,1,0]),('D-X',[0,-1,0,1]),('D-Y',[0,0,-1,1]),('I',[1,-1,-1,1])]:
                    op,v=effect(u['T'],cut,coeff)
                    lim=2 if name=='I'else 1
                    beyond=(op=='=' and abs(v)>lim) or(op=='>'and v>=lim)or(op=='<'and v<=-lim)
                    table.append(dict(n=n,method=k,scope=label,cut=cut,contrast=name,relation=op,segments=v,years=v*H,bin_limit=lim,exceeds='unknown' if op=='?' else str(beyond)))
        for arm in arms:
            g=clocks[(clocks.method==k)&(clocks.arm==arm)].set_index('n').loc[list(ns)]
            cut=min(g.cut)
            op,v=effect(g['T'],cut,[-1,1])
            obs=[t if t>=0 and t<=cut else -1 for t in g['T']]
            nr=[sum(int(float(x))<=cut for x in text.split())for text in g['returns']]
            pairs.append(dict(arm=arm,method=k,cut=cut,T96=obs[0],T128=obs[1],sign96=g.sign.iloc[0] if obs[0]>=0 else 0,sign128=g.sign.iloc[1] if obs[1]>=0 else 0,
                    relation=op,difference128_96=v,returns96=nr[0],returns128=nr[1]))
    save('effects',table);save('grid-events',pairs)
def main():
    lib=library()
    runs=[];clocks=[];summary=[];pulses=[];durations=[];phases=[];view=[];edge_rows=[];gaps=[];series={};short={};old_check=[]
    def add(metric):
        r,z,f=metric
        summary.append(r);pulses.extend(z);durations.extend(f)
        return r
    for arm in arms:
        start,count,m=spec[arm]
        length=max(int(raw(arm,n)['stop'])-start for n in ns)
        bg=dense_bg(lib,start,length,m)
        print('background',arm,len(bg),flush=True)
        for n in ns:
            info,a,v,d,dv,e,axis,peri,ell=prepare(lib,arm,n,bg)
            runs.append(info)
            short_arm=start<1500
            if short_arm:
                z=old(arm,n);x=z['state'][:,:,0]
                ca=centered_history(x,clock[:201])
                cv=velocities(lib,x,clock[:201],arm);cv[0]=x[0];cv=centered_history(cv,clock[:201])
                assert max(abs(ca[:len(a)]-a))<1e-6 and max(abs(cv[:len(v)]-v))<1e-6
                a,v=ca,cv
            clocks.extend(boundaries(a,v,arm,n));series[arm,n]=(a,v)
            for i in range(len(a)):
                edge_rows.append(dict(arm=arm,n=n,edge=i+1300,angle=a[i],physical=v[i],e=e[(i+1300-start)*m] if start<=1300+i<=info['stop'] else np.nan,
                    source='new' if i+1300>1500 else 'archived'))
            coord=start+np.arange(len(d))/m
            b=bg[:len(d)]
            if short_arm:
                phases.extend(phase_holdout(arm,n,coord,d,b,peri,ell,m))
                y=raw(arm,n)['dense'];step=m//64
                h=base.anchor()[...,0]
                ix=65*(start-1300+np.arange(len(y))[:,None])+np.arange(2,66)
                bb=np.vstack((clock[start-1300][None],h[ix].reshape(-1,3,4)))
                xx=np.vstack((raw(arm,n)['state'][0],y[:,step-1::step].reshape(-1,4)))
                for obs,tg,ini in [('canonical',d,xx),('velocity',dv,velocities(lib,xx,bb,arm))]:
                    old64=offset(ini,bb,tg[0])
                    delta=max(abs(old64-tg[::step]))
                    old_check.append(dict(arm=arm,n=n,observer=obs,common64_angle_gap_deg=delta,
                        same_outside_labels=np.array_equal(abs(old64)>180,abs(tg[::step])>180),max_background_component_gap=max(abs(bb-b[::step]).ravel())))
            for obs,x in [('canonical',d),('velocity',dv)]:
                for rate in ([64,2000,8000,16000,32000] if short_arm else [64,256]):
                    stride=m//rate
                    xx=x[::stride];t=coord[::stride]
                    for width in ([0,1,5] if short_arm and rate>=2000 else [0]):
                        y,h=boxcar(xx,rate,width)
                        u=t[h:h+len(y)]
                        key=dict(arm=arm,n=n,observer=obs,rate=rate,filter_P0=width)
                        r=add(samples(u,y,key))
                        r['filter_points']=2*h+1
                        r['filter_years']=(2*h+1)*H/rate if width else 0.
                        if short_arm:
                            first=u<=start+1;last=u>=start+3
                            r.update(slope_first_degyr=slope(u[first],y[first]),slope_last_degyr=slope(u[last],y[last]),
                                mean_e_first=np.mean(e[:m]),mean_e_last=np.mean(e[-m:]),mean_a_first=np.mean(axis[:m]),mean_a_last=np.mean(axis[-m:]))
                            if rate==m and obs=='canonical':
                                short[arm,n,width]=(u,y)
            if short_arm:
                record=pd.DataFrame(dict(arm=arm,n=n,coordinate=coord,angle=d,velocity=dv,e=e,a=axis))
                for width in [1,5]:
                    y,h=boxcar(d,m,width);record[f'mean{width}']=np.pad(y,h,constant_values=np.nan)
                view.append(record.iloc[::8])
            else:
                view.append(pd.DataFrame(dict(arm=arm,n=n,coordinate=coord,angle=d,velocity=dv,e=e,a=axis)).iloc[::4])
    for arm in arms:
        a,v=series[arm,ns[0]];b,w=series[arm,ns[1]]
        lim=min(len(a),len(b))
        for tag,p,q in [('canonical',a,b),('velocity',v,w)]:
            delta=abs(p[:lim]-q[:lim]);seg=0 if arm in arms[:2] else 200
            def at(h):
                z=np.flatnonzero(delta[seg:]>h);return 1300+seg+z[0] if z.size else -1
            gaps.append(dict(arm=arm,observer=tag,from_edge=1300+seg,through=1299+lim,over1=at(1),over10=at(10),over90=at(90),initial=delta[seg],end=delta[-1],peak=max(delta[seg:]),peak_at=1300+seg+np.argmax(delta[seg:])))
    save('runs',runs);c=save('clocks',clocks);timing(c)
    save('cadences',summary);save('passages',pulses);save('durations',durations);save('harmonic-test',phases);save('edges',edge_rows)
    save('grid-gaps',gaps);save('old-samples',old_check)
    pd.concat(view).to_csv('display.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    print(len(runs),'paths',len(clocks),'clocks',len(summary),'cadence and smoothing checks')
if __name__=='__main__':main()
