"""Read archived outputs only. Reconstruct event times, guards and factorial bounds."""
from refine import *
src=dest.parent/'neon'/'data'
def read(p):return pd.read_csv(p,float_precision='round_trip')
gm=4*np.pi**2
def angle(p):
    centre=.5*(p[:,0]+p[:,1])
    x,y,u,v=(p[:,3]-centre).T
    r=np.hypot(x,y); h=x*v-y*u
    phi=np.arctan2(-u*h/gm-y/r,v*h/gm-x/r)
    X,Y,U,V=(p[:,2]-centre).T
    R=np.hypot(X,Y); F=X*V-Y*U; g=1.03*gm
    a=1/(2/R-(U**2+V**2)/g)
    k=V*F/g-X/R;l=-U*F/g-Y/R
    b=1/(1+np.sqrt(1-k*k-l*l));s=(X*U+Y*V)/np.sqrt(g*a)
    lam=np.arctan2(Y/a+l+b*s*k,X/a+k-b*s*l)-s
    return 2*(phi-lam)
def calc(q):
    x,y,u,v=(q[:,3]-q[:,:2].mean(axis=1)).T
    r=np.hypot(x,y);h=x*v-y*u
    e=np.hypot(v*h/gm-x/r,-u*h/gm-y/r);a=1/(2/r-(u*u+v*v)/gm)
    good=np.isfinite(q).all((1,2))&(e<.99)&(a>0)&(a<5)
    n=np.flatnonzero(np.r_[~good,True])[0];assert not np.any(good[n:])
    t=np.arange(n)*H;d=np.unwrap(angle(q[:n]))
    d=np.degrees(d-np.median(d[(t>=6000)&(t<=12000)]))
    med=pd.Series(d).rolling(3,center=True,min_periods=1).median().to_numpy()
    def first(arr):
        i=np.flatnonzero((abs(arr)>180)&(t>=6000))
        return int(i[0]) if len(i) else -1
    seg=first(d);seg3=first(med)
    above=(abs(d)>180)&(t>=6000)
    return dict(seg_unlock=seg,t_unlock_seg=t[seg] if seg>=0 else np.nan,t_unlock_med3=t[seg3] if seg3>=0 else np.nan,
       sign_unlock=int(np.sign(d[seg])) if seg>=0 else 0,n_returns=int(np.sum(above[:-1]&~above[1:])),
       n_crossings=int(np.sum(~above[:-1]&above[1:])),t_valid_end=t[-1],valid_last=n-1,e_max_post=e[1230:n].max(),e_end=e[n-1],
       invalid_tail=len(q)-n,nonfinite_tail=int(np.count_nonzero(~np.isfinite(q).all((1,2)))),final_angle_deg=d[-1])
def same(x,y,tol=1e-7):np.testing.assert_allclose(x,y,rtol=0,atol=tol,equal_nan=True)
def check():
    na=read(src/'p1a_amplitude_17edges.csv')
    c=read('part1/amplitudes.csv')
    assert np.array_equal(na.global_seg,c.edge) and len(na)==17
    v=na.abs_A20_over_A6_minus_1
    same(v,abs(na.A20/na.A6-1),5e-15)
    delta=abs(v/c.difference-1)
    assert delta.max()<1e-8
    pd.DataFrame(dict(edge=c.edge,Neon=v,Codex=c.difference,relative_diff=delta)).to_csv(dest/'amplitude.csv',index=False)
    print('A',np.median(v),np.median(c.difference),'max rel',delta.max())
    b=pd.concat([read(src/x) for x in ('p1b_orders_timing.csv','p1b_sensitivity_1453.csv')])
    part2=read(src/'p2_all_runs.csv')
    out=[];fixed={}
    for part,tab in ((1,b),(2,part2)):
        folder=src/('p1b_states' if part==1 else 'p2_states')
        assert len(tab)==len(list(folder.glob('*.npz')))==(31 if part==1 else 126)
        for row in tab.itertuples():
            k=row.start_seg if part==1 else 1230
            ph=6 if part==1 else row.phase
            tag=row.tag if part==1 else f'p2_p{ph:02d}_L{row.max_L:02d}_{row.arm}_{row.rtag}'
            z=np.load(folder/(tag+'.npz'))
            assert str(z['tag'])==tag and z['guard_hits']==row.guard_hits and z['max_L']==row.max_L
            st=z['states'];his=history(ph,k)
            assert np.array_equal(his[-1],st[0]),tag
            if part==1 and 'fix' in tag:
                x=st[:,:3];assert np.array_equal(x,fixed.setdefault((k,row.res_label),x))
            u=calc(np.concatenate([his[:-1],st]))
            end=u['valid_last']
            same(z['time'][:end-k+1],np.arange(k,end+1)*H)
            assert row.seg_unlock==u['seg_unlock'] and row.sign_unlock==u['sign_unlock']
            assert row.unlocked==(row.seg_unlock!=-1)
            same(row.t_unlock_yr if part==1 else row.t_unlock_seg,u['t_unlock_seg'])
            if part==2:
                for key in ('t_unlock_med3','t_valid_end','e_max_post','e_end','n_returns','n_crossings'):same(getattr(row,key),u[key])
                for key in ('w10','w11','w12','dw_sham'):same(getattr(row,key),z[key])
                assert row.escaped==(u['invalid_tail']>0)==(row.guard_hits>0)
                if u['invalid_tail']!=u['nonfinite_tail']:print(tag,'finite beyond cut',u['invalid_tail']-u['nonfinite_tail'],u['valid_last'])
            else:
                assert row.any_return==(u['n_returns']>0)
            out.append(dict(part=part,tag=tag,phase=ph,start=k,L=row.max_L,guard=row.guard_hits,**u))
    total=pd.DataFrame(out)
    total.to_csv(dest/'audit.csv',index=False)
    print('states',len(total),'guards',sum(total.guard>0),'hits',sum(total.seg_unlock>=0))
    print(total[total.part==1].groupby(['start','L','seg_unlock']).size().to_string())
    print(part2[part2.guard_hits>0].groupby(['suite','unlocked']).size().to_string())
    return part2
def contrasts(df):
    fact=read(src/'p2_competition_factorial.csv')
    rows=[]
    for r in fact.itertuples():
        k=r.neighbour_k
        a=df[(df.phase==r.phase)&(df.max_L==20)&(df.rtag==r.rtag)].set_index('arm')
        for w in (0,.5):
            labels=['w11_1000','w11_0500' if w else 'w11_0000',f'only_{k}_off',f'half11_{k}off' if w else f'both_11_{k}_off']
            g=a.loc[labels]
            t=g.t_unlock_seg.to_numpy();cut=g.t_valid_end.min()
            visible=t<=cut+1e-7;v=np.where(visible,t,cut)
            s=np.array([1,-1,-1,1]);sign=set(s[~visible])
            kind={(): 'observed',(1,): 'lower',(-1,): 'upper',(-1,1):'unknown'}[tuple(sorted(sign))]
            value=v@s
            supplied=r.interaction_half11_rtl if w else r.interaction_I_rtl
            same(value,supplied)
            rows.append(dict(phase=r.phase,k=k,res=r.rtag,w11=w,cut=cut,B=v[0],T=v[1],N=v[2],D=v[3],
                censored=''.join(np.array(list('BTND'))[~visible]),neighbor=v[2]-v[0],effect_if_on=v[1]-v[0],
                effect_if_off=v[3]-v[2],restricted_I=value,unrestricted_kind=kind,reported=supplied))
    x=pd.DataFrame(rows);assert len(x)==24
    x.to_csv(dest/'contrasts.csv',index=False)
    print(x.groupby(['w11','unrestricted_kind']).size().to_string())
    print(x[(x.w11==.5)&(x.k==10)][['phase','res','censored','effect_if_on','effect_if_off','restricted_I','unrestricted_kind']].round(2).to_string(index=False))
if __name__=='__main__':contrasts(check())
