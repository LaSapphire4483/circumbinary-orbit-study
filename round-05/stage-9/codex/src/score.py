"""Stage 9 edge, kinematic, persistence and segment-mean scores."""
from run import *
from projection import harmonics,series
def load(fn,lib):
    z=np.load(fn)
    s,n,sub=map(int,[z['start'],z['n'],z['sub']]);arc=archive(9)
    assert z['arms'].tolist()==labels and float(z['omegaH'])==omegaH
    assert np.array_equal(z['states'][0,:3],arc[s,:3]) and np.all(z['states'][0,3:]==arc[s,3])
    c=z['con'].max(axis=0);rows=[];wrows=[];kept=[];peak=[]
    for j,g in enumerate(labels):
        stop=int(z['last'][j]);l=stop-s;guard=int(z['bad'][j])
        u=z['states'][:l+1,[0,1,2,3+j]]
        whole=np.concatenate([arc[:s],u]); hit,d=outer(whole)
        outside=abs(d)>180
        pers=np.flatnonzero(outside[:-2]&outside[1:-1]&outside[2:]&(np.arange(len(d)-2)*H>=6000))
        strong=int(pers[0]) if len(pers) else -1
        vel=[]
        for i,st in enumerate(u):
            f=weights[j]*(0 if (i==0 and g.endswith('r')) else 1)
            v=vcorr(lib,st,f,.5*omegaH*i if g=='S' else 0)
            assert v is not None
            vel.append(v)
        vel=np.asarray(vel);dv=np.linalg.norm(vel[:,3,2:]-u[:,3,2:],axis=1)
        vhit,vd=outer(np.concatenate([arc[:s],vel]))
        t=H*np.arange(stop+1);t[s+1:]-=H/2
        complex_e=np.r_[measures(arc[:s+1])[0][:,0],z['trans'][:l,j]]
        assert np.isfinite(complex_e).all()
        hh=event(complex_e,t)[0]
        m=z['stats'][:l,j]; assert np.isfinite(m).all()
        off=np.r_[0.,np.cumsum(m[:,0])]
        angles=np.vstack([m[:,2],m[:,3]])+off[:-1]
        zed,a=measures(u);ecc=abs(zed[:,0])
        h=np.linalg.norm(u[:,1,:2]-u[:,0,:2],axis=1)/(2*a[:,0])
        arg=np.argmax(ecc)
        peak.append(dict(start=s,n=n,arm=g,edge=s+arg,e=ecc[arg],alpha=h[arg],e_dense=m[:,4].max()))
        row=dict(start=s,n=n,arm=g,status=str(z['status']),stop=stop,fail=guard,guard_step=int(z['when'][j]),
             hit=hit,vhit=vhit,persist=strong,raw=hit*H if hit>=0 else np.nan,velocity=vhit*H if vhit>=0 else np.nan,
             triple=strong*H if strong>=0 else np.nan,hann=hh,cut=stop*H,ref_shift=(hit-1385)*H if hit>=0 else np.nan,
             by1385='yes' if 0<=hit<=1385 else ('no' if stop>=1385 else 'unknown'),
             offset1385=d[1385] if stop>=1385 else np.nan,switch_dv=dv[0],max_dv=dv.max(),end_offset=d[-1],
             returns=int(np.sum(outside[hit:-1]&~outside[hit+1:])) if hit>=0 else 0,emax=m[:,4].max(),eend=ecc[-1],
             turns11=off[-1]/(2*np.pi),range11=np.ptp(angles)/(2*np.pi),maxjump=m[:,1].max(),dE=c[0],dL=c[1])
        rows.append(row)
        ix=np.arange(s+1,stop+1)
        for i in range(l):
            kept.append(dict(start=s,n=n,arm=g,edge=ix[i],outer=d[ix[i]],velocity=vd[ix[i]],turns=m[i,0]/(2*np.pi),
                emax=m[i,4],mean_a=m[i,5]/sub,peak10=m[i,6]if m[i,22] else np.nan,peak12=m[i,14]if m[i,23] else np.nan))
        windows={'all':np.ones(l,bool)}
        if hit>0:windows.update(before=ix<hit,cross=ix==hit,after=ix>hit)
        else:windows.update(no_loss=ix>0)
        for window,mask in windows.items():
            arr=m[mask]
            if not len(arr):continue
            offsets=np.r_[0.,np.cumsum(arr[:,0])]
            rng=np.ptp(np.vstack([arr[:,2],arr[:,3]])+offsets[:-1])/(2*np.pi)
            for b,pair in enumerate(('10-11','11-12')):
                col=6+8*b
                vals=arr[:,col:col+8]; active=int(arr[:,22+b].sum())
                longest=carry=0
                for v in vals:
                    longest=max(longest,carry+v[2],v[4])
                    carry=(carry if v[2]==sub else 0)+v[3]
                wrows.append(dict(start=s,n=n,arm=g,window=window,pair=pair,segments=len(arr),active_samples=active,
                    turns=offsets[-1]/(2*np.pi),range_turns=rng,max_bare=vals[:,6].max(),max_retained=vals[:,0].max()if active else np.nan,
                    frac_over=vals[:,1].sum()/active if active else np.nan,days_max=longest*H/sub*365.25 if active else np.nan,
                    simultaneous=int(vals[:,5].sum()) if active else np.nan,frac_both=vals[:,5].sum()/active if active else np.nan))
    return rows,wrows,kept,peak
def contrasts(x):
    pairs=[];effects=[]
    for (s,n),p in x.groupby(['start','n']):
        a=p.set_index('arm')
        for key,extra in [('raw',0),('velocity',0),('hann',.5),('triple',2)]:
            b=a.at['B',key]
            for g in labels[1:]:
                cut=min(a.at['B','cut'],a.at[g,'cut'])-extra*H
                arm=a.at[g,key];k,dt=contrast(b,arm,cut)
                sign='later' if k in ('observed','lower') and dt>0 else ('earlier' if k in ('observed','upper') and dt<0 else ('equal' if k=='observed' and dt==0 else 'unknown'))
                pairs.append(dict(start=s,n=n,mode=key,arm=g,base=b,event=arm,cut=cut,kind=k,years=dt,sign=sign,
                    capped=(arm if arm<=cut else cut)-(b if b<=cut else cut),guard=a.at[g,'fail']))
            for change,names in [('step',['B','T','N','D']),('ramp',['B','Tr','Nr','Dr'])]:
                q=a.loc[names];cut=q.cut.min()-extra*H
                if a.at['B','stop']<s+extra or q.stop.min()<s+extra:continue
                t=q[key].to_numpy();seen=t<=cut+1e-8
                v=np.where(seen,t,cut);sg=np.array([1,-1,-1,1])
                kind={(): 'observed',(1,): 'lower',(-1,): 'upper',(-1,1):'unknown'}[tuple(sorted(set(sg[~seen])))]
                effects.append(dict(start=s,n=n,mode=key,protocol=change,cut=cut,
                   censored=''.join(np.array(list('BTND'))[~seen]),B=v[0],T=v[1],N=v[2],D=v[3],
                   gain_on=v[1]-v[0],gain_off=v[3]-v[2],restricted=v@sg,kind=kind))
    return pd.DataFrame(pairs),pd.DataFrame(effects)
