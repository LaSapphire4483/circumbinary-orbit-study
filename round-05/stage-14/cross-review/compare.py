"""Stage 14 independent comparisons at matched boundaries and finer cadences."""
from score import *
armtags=dict(zip(arms,'FXYD'))
def elements(x,b):
    cm=b[:,:2].mean(axis=1);u=x-cm
    e,w,a,M=el(u)
    dx,dy=(b[:,1,:2]-b[:,0,:2]).T
    h=.25*(dx**2+dy**2)/a**2
    beta=np.arctan2(dy,dx);de=real();dh=real()
    info={'e':e,'a':a,'h':np.sqrt(h),'j':u[:,0]*u[:,3]-u[:,1]*u[:,2]}
    for k in (10,11):
        phi=k*M+2*(w-beta);psi=np.angle(np.exp(1j*phi))
        info[f'phi{k}']=psi
        coeff=np.array([cs.envelope(z,q,ct.byref(de),ct.byref(dh),k,20) for z,q in zip(e*e,h)])
        info[f'amp{k}']=mu/a*coeff
    assert e.max()<=.44 and a.min()>0 and a.max()<5 and max(info['h'])<=.21 and min(info['j'])>0
    return info
def detect(d,rate):
    y=abs(d)>180;edge=1300+np.arange(len(d))/rate
    out=np.flatnonzero(y[1:]&~y[:-1])+1;inside=np.flatnonzero(~y[1:]&y[:-1])+1
    def ix(w):return ' '.join(f'{s:.6f}'for s in edge[w])
    return dict(first=edge[out[0]] if len(out) else -1,sign=np.sign(d[out[0]]) if len(out) else 0,entries=ix(out),returns=ix(inside),
                count=len(inside),last_entry=edge[out[-1]] if len(out) else -1,peak=max(abs(d)),end=d[-1],max_step=max(abs(np.diff(d))))
def gaps(edges):
    rows=[]
    for a in arms:
        for u,v in [('C96000','C128000'),('N96000','N128000'),('C96000','N96000'),('C128000','N128000')]:
            delta=abs(edges[(u,a)]-edges[(v,a)])
            def first(k):
                w=np.flatnonzero(delta>k);return int(1300+w[0]) if w.size else -1
            rows.append(dict(arm=a,left=u,right=v,over1=first(1),over10=first(10),over90=first(90),premax=max(delta[:84]),
                max1384=max(delta[:85]),at1423=delta[123],max1423=max(delta[:124]),peak=max(delta),at_peak=1300+np.argmax(delta),
                end=delta[-1],end_wrapped=abs((delta[-1]+180)%360-180)))
    table(rows,'gaps.csv')
def contrasts(group,n,clocks):
    coeff={'X-F':[-1,1,0,0],'D-Y':[0,0,-1,1],'Y-F':[-1,0,1,0],'D-X':[0,-1,0,1],'I':[1,-1,-1,1]}
    for key in ['T','median','persistent','velocity']:
        rows=[next(r for r in clocks if r['clock']==key and r['team']==group and r['n']==n and r['arm']==a) for a in arms]
        cut=min(r['cut']for r in rows)
        for effect,w in coeff.items():
            c=[j for j,r in zip(w,rows) if j and not 0<=r['first']<=cut]
            if not c:op='='
            elif min(c)>0:op='>'
            elif max(c)<0:op='<'
            else:op='?'
            value=sum(j*(r['first']if 0<=r['first']<=cut else cut) for j,r in zip(w,rows)) if op!='?' else np.nan
            yield dict(team=group,n=n,clock=key,cut=cut,effect=effect,relation=op,segments=value,years=value*H)
def run():
    Cref=read(C/'events.csv').set_index(['n','arm'])
    Nref=read(N/'data/b_events.csv').set_index(['n_steps_seg','arm'])
    Ntrack=read(N/'data/b_trajectories.csv').set_index(['n_steps_seg','edge'])
    Namp=read(N/'data/b_harmonics.csv').set_index(['n_steps_seg','arm','edge']).sort_index()
    Ctrack=read(C/'edges.csv').set_index(['n','arm','edge']).sort_index()
    d64=np.ascontiguousarray(np.vstack((bd[:1],inner.reshape(-1,3,4))))
    k=0;allcl=[];stats=[];pulse=[];rep=[];edge={};series=[];harmonics=[];comparison=[];fine=[]
    for team,n in itertools.product('CN',ns):
        tag=team+str(n);zero=[]
        for j,arm in enumerate(arms):
            ident=dict(team=team,n=n,arm=arm)
            z=load(N/f'data/b_states/b14_{arm}_rk8_kahan_{n}.npz' if team=='N' else C/f'data/{arm}_{n}.npz')
            x,y=unpack(z,team,200,n)
            assert equal(x[0],start)
            if team=='N':
                assert str(z['arm'])==arm and (-z['dw10'],-z['dw11'])==bits[arm] and not z['guard_reason']
            else:assert str(z['name'])==arm
            k+=200*n
            zero.append(y[0,:28])
            if arm=='drop10' or (arm=='full' and team=='N'):
                if team=='N':
                    code='base'if arm=='full'else'w10'
                    old=load(O/f'neon/data/b_states/b_{code}_rk8_d_kahan_epdbl_{n}.npz')
                    xo,yo=old['planet_edges'],old['planet_dense']
                else:
                    old=load(O/f'codex/data/K_{n}.npz')
                    xo,yo=old['state'][...,0],old['dense'][...,0]
                    assert equal(old['back'],z['back']) and equal(old['records'],z['records'])
                assert equal(x,xo) and equal(y,yo)
                rep.append(dict(**ident,edge_match=201,sample_match=12800))
            q=np.vstack((start,y.reshape(-1,4)))
            assert equal(q[::64],x)
            a=offset(x,bd);v=vel(q,d64,arm,64);dv=offset(v[::64],bd)
            edge[tag,arm]=a
            clocks=events(a,dv);allcl.extend([dict(**ident,**r)for r in clocks])
            elem=elements(q,d64)
            e=elem['e'];sma=elem['a']
            peak_gap=max(abs(dv-a))
            T,med,pers,phys=clocks
            assert all(r['n_return']==0 and r['first']==T['first'] and r['sign']==T['sign'] for r in clocks)
            assert [r['cut'] for r in clocks]==[1500,1499,1498,1500]
            if team=='N':
                r=Nref.loc[(n,arm)]
                assert [T['first'],med['first'],pers['first'],phys['first']]==[r.raw,r.med3,r.persist3,r.phys_raw]
                assert r.sign==r.med3_sign==r.persist3_sign==r.phys_sign==T['sign']
                assert r.n_returns==r.phys_n_returns==r.total_guards==0 and not r.escaped
                tr=Ntrack.loc[n,'theta_'+armtags[arm]+'_deg'].to_numpy()
                assert abs(max(e[::64])-r.e_peak)<1e-9
                comp=Namp.loc[(n,arm)]
                for m in (10,11):
                    phi=elem[f'phi{m}'][::64];h=elem[f'amp{m}'][::64]
                    gap=abs(np.degrees(phi)-comp[f'phi{m}_deg'].to_numpy())
                    angle_err=max(abs((gap+180)%360-180))
                    amp_err=max(abs(h-comp[f'env_{m}_AU2yr2'].to_numpy()))
                    hg=max(abs(-h*np.cos(phi)-comp[f'H{m}_formal'].to_numpy()))
                    comparison.append(dict(n=n,arm=arm,k=m,max_phase_err_deg=angle_err,max_amp_err=amp_err,max_scalar_err=hg))
                assert abs(peak_gap-r.max_abs_phys_minus_can_deg)<1e-6
            else:
                r=Cref.loc[(n,arm)]
                assert [T['first'],med['first'],pers['first'],phys['first']]==[r['T'],r.med,r.pers,r.v_T]
                assert r.sign==r.med_sign==r.pers_sign==r.v_sign==T['sign']
                assert r.returns==r.v_returns==r.guard==0
                tr=Ctrack.loc[(n,arm)].angle.to_numpy()
                assert max(abs(dv-Ctrack.loc[(n,arm)].physical.to_numpy()))<1e-6
            error=max(abs(a-tr))
            assert error<1e-6
            stats.append(dict(**ident,T=T['first'],sign=T['sign'],stop=1500,steps=n*200,guards=0,returns=T['n_return'],peak=max(abs(a)),
                      peak_edge=1300+np.argmax(abs(a)),end=a[-1],max_observer_gap=peak_gap,max_rescore_err=error,
                      e_edge=max(e[::64]),e_dense=max(e),a_min=min(sma),a_max=max(sma),max_ratio=max(elem['h']),min_j=min(elem['j'])))
            for key,obs,boundary in [('canonical',q,a),('velocity',v,dv)]:
                for rate in (32,64):
                    d=offset(obs[::64//rate],d64[::64//rate])
                    gap=d[::rate]-boundary
                    winding=np.rint(gap/360)
                    assert max(abs(gap-360*winding))<1e-6
                    event=detect(d,rate)
                    pulse.append(dict(**ident,channel=key,rate=rate,winding=max(abs(winding)),**event))
                    if rate==64 and arm in ('full','drop10'):
                        coord=np.arange(len(d))/rate+1300
                        lo=(1383 if arm=='full' else 1422)
                        m=(lo<=coord)&(coord<=lo+1.5)
                        fine.append(pd.DataFrame(dict(**ident,channel=key,boundary=coord[m],angle=d[m])))
            for rate,first,last in [(1,1300,1384),(1,1300,1500),(1,1300,1383),(64,1301,1383),(32,1301,1383)]:
                stride=64//rate;sl=slice((first-1300)*64+(stride if rate>1 else 0),(last-1300)*64+1,stride)
                for l in (10,11):
                    phi=elem[f'phi{l}'][sl];amp=elem[f'amp{l}'][sl]
                    Z=np.mean(np.exp(1j*phi))
                    harmonics.append(dict(**ident,k=l,retained=1-bits[arm][l-10],rate=rate,start=first,stop=last,count=len(phi),
                            e_min=min(e[sl]),e_med=np.median(e[sl]),e_peak=max(e[sl]),median_amp=np.median(amp),
                            mean_amp=np.mean(amp),peak_amp=max(amp),R=abs(Z),phase=np.degrees(np.angle(Z))))
        assert all(equal(zero[0],r)for r in zero[1:])
        f,x,y,d=[edge[tag,t]for t in arms]
        ia=d-x-y+f
        if team=='N':assert max(abs(ia-Ntrack.loc[n,'I_theta_deg'].to_numpy()))<1e-6
        series.append(pd.DataFrame(dict(team=team,n=n,edge=np.arange(1300,1501),F=f,X=x,Y=y,D=d,X_F=x-f,D_Y=d-y,Y_F=y-f,D_X=d-x,I=ia)))
        print('checked',team,n,flush=True)
    assert k==358400000
    print('steps',k)
    a=table(stats,'events.csv')
    p=table(pulse,'sampling.csv')
    table(allcl,'clocks.csv');table(rep,'native.csv')
    table(harmonics,'harmonics.csv')
    pd.concat(fine).to_csv(A/'transitions.csv',index=False)
    pd.concat(series).to_csv(A/'angles.csv',index=False)
    err=table(comparison,'phase-check.csv')
    gaps(edge)
    table([r for u in 'CN' for n in ns for r in contrasts(u,n,allcl)],'effects.csv')
    print('maximum harmonic errors',err.iloc[:,3:].max().to_dict())
    print('max rescore err',a.max_rescore_err.max(),'bounds',a.e_dense.max(),a.max_ratio.max(),a.a_min.min(),a.a_max.max(),a.min_j.min())
    print(p.groupby(['arm','channel','rate'])[['first','count','winding']].agg(['min','max']).to_string())
if __name__=='__main__':run()
