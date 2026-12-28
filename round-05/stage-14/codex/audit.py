"""Independent raw replay of diagnostics. Includes exploratory dense sampling checks."""
from analyze import *
from initial_observer import elements
def external(q):
    cm=q[:,:2].mean(axis=1)
    e,phi,_=elements(q[:,3]-cm,mu)
    assert e.min()>1e-10
    _,_,lam=elements(q[:,2]-cm,1.03*mu)
    return 2*(phi-lam)
def main():
    t=pd.read_csv('events.csv',keep_default_na=False)
    angles=pd.read_csv('edges.csv')
    q0=past[:1301]
    u=np.degrees(np.unwrap(external(q0)));time=np.arange(1301)*H
    d0=u-np.median(u[(time>=6000)&(time<=12000)])
    assert max(abs(d0[time>6000]))<180
    ar=anchor()[...,0];j=65*np.arange(200)[:,None]+np.arange(2,66)[None,:]
    rows=[];log=[]
    for r in t.itertuples(index=False,name=None):
        r=dict(zip(t.columns,r))
        a,n=r['arm'],r['n']
        z=np.load(f'data/{a}_{n}.npz')
        edges=z['state'][:,:,0]
        m=len(edges)-1
        p=np.concatenate([bg[:m+1],edges[:,None]],axis=1)
        with_history=np.concatenate([past[:1300],p])
        assert len(p)==m+1
        base=np.degrees(np.unwrap(external(with_history)))
        base-=np.median(base[:1301][(time>=6000)&(time<=12000)])
        target=angles[(angles.n==n)&(angles.arm==a)].angle.to_numpy()
        residual=max(abs(base[1300:]-target));assert residual<1e-6
        g=ar[j[:m]].reshape(-1,3,4)
        q=np.concatenate([g,z['dense'][...,0].reshape(-1,1,4)],axis=1)
        assert np.array_equal(q[63::64],p[1:])
        dense=np.concatenate([p[:1],q])
        for density in (1,32,64):
            phase=external(dense[::64//density])
            y=np.degrees(np.unwrap(phase)-phase[0])+d0[-1]
            hit=np.abs(y)>180
            entries=np.flatnonzero(hit[1:]&~hit[:-1])+1
            ret=np.flatnonzero(~hit[1:]&hit[:-1])+1
            gap=y[::density]-target
            turn=np.rint(gap/360).astype(int)
            assert max(abs(gap-360*turn))<1e-6
            if density==1:
                assert (int(entries[0])+1300 if len(entries) else -1)==r['T']
                assert len(ret)==r['returns'] and not turn.any()
            def times(indices):
                return ' '.join('%g'%v if density==1 else f'{v:.6f}' for v in (1300+indices/density))
            def first_time(seq):
                return 1300+seq[0]/density if len(seq) else -1
            rows.append(dict(arm=a,n=n,density=density,cut=r['stop'],first=first_time(entries),
                first_sign=int(np.sign(y[entries[0]])) if len(entries) else 0,
                entries=times(entries),returns=times(ret),return_count=len(ret),
                first_winding_difference=1300+np.flatnonzero(turn)[0] if turn.any() else -1,
                max_abs_turns=max(abs(turn)),max_increment_deg=max(abs(np.diff(y)),default=0),
                canonical_max_error_deg=residual))
    pd.DataFrame(rows).to_csv('sampling.csv',index=False)
    eff=pd.read_csv('effects.csv')
    for row in eff.to_dict('records'):
        n,k,cut=row['n'],row['clock'],row['cut']
        d=t[t.n==n].set_index('arm')[k].to_dict()
        op,val=effect([d[a] for a in arms],weights[row['effect']],cut)
        assert op==row['relation'] and (val==row['segments'] or np.isnan(val))
        if op=='=' and row['effect']=='I':
            assert val==(d['both']-d['drop10'])-(d['drop11']-d['full'])==(d['both']-d['drop11'])-(d['drop10']-d['full'])
    print(len(rows),'sampling records and',len(eff),'contrasts verified')
    print('maximum alternate angular residual (deg)',max(r['canonical_max_error_deg'] for r in rows))
if __name__=='__main__':main()
