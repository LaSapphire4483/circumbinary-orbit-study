"""Independent common analysis on the binary rows. Pair maps never interleave solvers."""
from clocks18 import *
def rms(x):return np.sqrt(np.mean(np.square(x)))
def lengths(x):return norm(x/scale)
def matrix(side,j,n,pow10):
    seed=centres.iloc[j].seed;src=centres.iloc[j].source;cols=[]
    for ax in ['x','y','px','py']:
        f=f'{seed}_1720_{src}_{ax}_1e-0{pow10}_'
        root=PRI/('codex/data'if side=='C'else 'neon/data/b2_states')
        xx=[]
        for sign in 'mp':
            with load(root/(f+f'{sign}_{n}.npz'))as z:xx.append(z['state' if side=='C'else 'planet_edges'])
        u=(xx[1]-xx[0])/scale;cols.append(u/norm(u[0]))
    result=np.stack(cols,axis=-1)
    assert np.array_equal(result[0],np.eye(4))
    return result
def summarize(tr,provider,n,measure_matrix=True):
    rows=[];terms=[];pv=[];coefs=[]
    width=len(tr[0]);stride=(width-1)//20;assert stride in (1,256)
    def agg(vec):
        out=norm(vec);return np.r_[out[::stride],rms(out[1:])]if stride==256 else out
    def aggs(vec):
        return np.r_[vec[::stride],rms(vec[1:])]if stride==256 else vec
    tx=list(range(1720,1741))+([0]if stride==256 else [])
    for j,power in product(range(4),[8,7]):
        ctr=centres.iloc[j];key0=dict(team=provider,center=j,seed=ctr.seed,source=ctr.source,n=n,power=power)
        start=j*33;ref=tr[start];true=(tr[j//2*66]-tr[j//2*66+33])/scale
        actual=agg(true);d0=actual[0]
        cases=pairs[(pairs.center==j)&(pairs.power==power)]
        vec={};tags={}
        if measure_matrix:M=matrix(provider,j,n,power)
        for r in cases.itertuples():
            minus,plus=[tr[idx//32]for idx in [r.minus,r.plus]]
            dx=plus-minus;gap=dx/scale
            # Difference about the base first, to avoid large common terms.
            mid=((minus-ref)+(plus-ref))/scale
            signal=norm(gap);h=signal[0]
            assert abs(h-r.step)<1e-15
            amp=aggs(signal);G=amp/h
            tags[r.direction]=dict(**key0,direction=r.direction);U=gap/h
            vec[r.direction]=U
            vtarget=np.array([float.fromhex(getattr(r,'v_'+k))for k in ['x','y','px','py']])
            assert norm(vtarget-U[0])<1e-7
            mratio=agg(mid)/amp
            if measure_matrix:
                obs=U[-1];planned=M[-1]@vtarget;rounded=M[-1]@U[0]
                coefs.append(dict(**tags[r.direction],oldG=norm(planned),newG=G[-2],oldG_realized=norm(rounded),
                    err_planned=norm(planned-obs)/norm(obs),err_realized=norm(rounded-obs)/norm(obs),
                    E_old=norm(M[-1]@true[0]-true[-1])/actual[-2]if r.direction=='direct'else ''))
            err=agg(U*d0-true)/actual if r.direction=='direct'else None
            xgain=agg(U[:,:2]);pgain=agg(U[:,2:])
            for ix,t in enumerate(tx):
                vals=U[ix*stride] if t else [None]*4
                rows.append(dict(**tags[r.direction],t=t,h=h,G=G[ix],Gr=xgain[ix],Gp=pgain[ix],mid=mratio[ix],signal=amp[ix]if t else signal[1:].min(),Rx=vals[0],Ry=vals[1],Rpx=vals[2],Rpy=vals[3],
                      E=err[ix]if err is not None else None,actual_gain=actual[ix]/d0 if err is not None else None))
            if measure_matrix:
                pv.append(pd.DataFrame(dict(**tags[r.direction],t=1720+np.arange(len(U))/stride,G=signal/h,mid=norm(mid)/signal)))
        for label in ('direct','flip','swap','swaprev','turn'):
            b={'direct':ctr.alpha,'flip':-ctr.alpha,'swap':ctr.swap_alpha,'swaprev':-ctr.swap_alpha,'turn':ctr.alpha}[label]
            tan='turn0' if label=='turn'else 'flat'
            part1=vec[tan]*np.sqrt((1-b)*(1+b));part2=vec['normal']*b;z=vec[label];pred=part1+part2
            tn,nn,ss,zz,rr=map(agg,[part1,part2,pred,z,pred-z])
            # Dot products use matching instants. The last row stacks all right endpoints.
            dot=(part1*part2).sum(axis=1)
            cc=np.r_[dot[::stride],dot[1:].mean()] if stride==256 else dot
            angle=np.degrees(np.arccos(np.clip((cc/(tn*nn)).astype(float),-1,1)))
            for ix,t in enumerate(tx):
                terms.append(dict(**tags[label],t=t,base=tan,b=b,T=tn[ix],N=nn[ix],angle=angle[ix],gain=zz[ix],predicted=ss[ix],error=rr[ix]/zz[ix],cancel=(tn[ix]+nn[ix])/ss[ix],reduction=1-ss[ix]/(tn[ix]+nn[ix])))
    return rows,terms,pv,coefs
def rawtr(side,n):
    tr={}
    for r in plan[plan.n==n].itertuples():
        x,y=raw(side,r)
        tr[r.offset//32]=np.vstack([x[0],y.reshape(-1,4)])
    assert set(tr)==set(range(132))
    return tr
def summarize_tables(rows,terms):
    a=pd.DataFrame(rows);d=pd.DataFrame(terms)
    grp=['team','center','direction','t']
    gates=[]
    for key,g in a.groupby(grp):
        def spread(g):return float(g.G.max()/g.G.min())
        h=max(spread(p)for _,p in g.groupby('n'));k=max(spread(p)for _,p in g.groupby('power'))
        E=g.E.max();allok=(g.signal.min()>1e-12 and g.mid.max()<=.1 and spread(g)<=1.10)
        gates.append(dict(**dict(zip(grp,key)),size_factor=h,step_factor=k,all_factor=spread(g),mid_max=g.mid.max(),signal_min=g.signal.min(),eligible=allok,direct_E_max=E,closure=(E<=.2 and allok)if np.isfinite(E) else ''))
    flags=write('gates',gates)
    a=a.merge(flags[grp+['eligible']],on=grp,validate='m:1')
    z=flags.set_index(grp)
    d['resolved']=[all(z.at[(r.team,r.center,di,r.t),'eligible'] for di in (r.direction,r.base,'normal'))for r in d.itertuples()]
    d['accepted']=d.resolved & (d.error<=.20)
    write('response',a);write('superposition',d)
    print('gates unresolved',flags[~flags.eligible].groupby(['team','center','direction']).t.apply(list).to_dict())
    print(d.query('t==1740').groupby('team').agg({'accepted':'sum','error':'max'}))
if __name__=='__main__':
    rows=[];terms=[];full=[];cols=[]
    for side,n in product('CN',grids):
        x,y,d,c=summarize(rawtr(side,n),side,n);rows+=x;terms+=y;full+=d;cols+=c
    write('matrix_check',cols)
    pd.concat(full,ignore_index=True).to_csv(L/'within.csv.gz',index=False)
    summarize_tables(rows,terms)
