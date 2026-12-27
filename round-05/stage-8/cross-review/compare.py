from audit import *
def threshold():
    v=read(src/'p2_all_runs.csv')
    x=read(src/'p2_strength_curve.csv')
    rows=[]
    def add(who,ph,res,w,base,trail,cut,guard,sample):
        kind,dt=contrast(base,trail,cut)
        support=('strong' if dt>=1500 and kind in ['lower','observed'] else 'short' if dt<1500 and kind in ['upper','observed'] else 'unknown')
        rows.append(dict(phase=ph,w11=w,source=who,method=res,sample=sample,base=base,arm=trail,common_cut=cut,guard=guard,kind=kind,delay=dt,support=support))
        return dt
    for ph in (1,6,9):
        for tag in ('tol12','tol13'):
            z=v[(v.phase==ph)&(v.max_L==20)&(v.rtag==tag)&v.arm.str.startswith('w11_')]
            base=z[z.w11==1].iloc[0]
            for r in z.itertuples():
                val=add('Neon',ph,tag,r.w11,base.t_unlock_seg,r.t_unlock_seg,min(base.t_valid_end,r.t_valid_end),int(r.guard_hits>0),'sealed')
                y=x[(x.phase==ph)&(x.w11==r.w11)].iloc[0]
                same(val,y['dt_'+tag[-2:]])
    for r in read('part2/pairs.csv').query('mode=="raw" and w10==1 and w12==1').itertuples():
        a=read('part2/events.csv')
        g=a[(a.phase==r.phase)&(a.n==r.n)&(a.slot==r.slot)].iloc[0]
        dt=add('Codex',r.phase,str(r.n),r.w11,r.b,r.t,r.cut,g.fail,'sealed')
        same(dt,r.years)
    z=read('check/events.csv')
    for ph in (1,6,9):
        df=z[(z.phase==ph)&(z.w10==1)&(z.w12==1)]
        b=df[df.w11==1].iloc[0]
        for r in df.itertuples():add('Codex',ph,str(r.n),r.w11,b.raw,r.raw,min(b.cut,r.cut),r.fail,'supplement')
    for fn in ('refined.csv','finer.csv'):
        d=read(dest/fn)
        for r in d[~d['repeat']].itertuples():
            b=d[(d.phase==r.phase)&(d.n==r.n)&(d.w11==1)].iloc[0]
            dt=add('Codex',r.phase,str(r.n),r.w11,b.raw,r.raw,min(b.cut,r.cut),r.fail,'post')
            same(dt,r.raw_delay)
    t=pd.DataFrame(rows).sort_values(['phase','w11','source','method'])
    assert not t.duplicated(['phase','w11','source','method']).any()
    t.to_csv(dest/'strength.csv',index=False)
    print(t.groupby(['source','sample']).size().to_string())
    print(t[(t.phase==6)&(t.w11==.1875)][['source','method','kind','delay','guard']].to_string(index=False))
def interaction():
    r=[]
    def save(name,res,source,on,off,neighbor,kind,actual):
        same(off-on,actual)
        r.append(dict(source=name,res=res,sample=source,on=on,off=off,neighbor=neighbor,kind=kind,difference=actual))
    for x in read(dest/'contrasts.csv').query('phase==9 and w11==.5 and k==10').itertuples():
        save('Neon',x.res,'sealed',x.effect_if_on,x.effect_if_off,x.neighbor,x.unrestricted_kind,x.restricted_I)
    for x in read('part2/interaction.csv').query('mode=="raw" and span==1500 and phase==9 and w11==.5 and neighbor==10').itertuples():
        assert x.observed
        save('Codex',str(x.n),'sealed',x.alone,x.conditional,x.neighbor_gain,'observed',x.I)
    a=read('check/neighbor.csv').sort_values('slot')
    assert a.edge.tolist()==[1386,1423,1336,-1] and a.stop.min()==1500
    b,t,n,d=a.raw.to_numpy()
    save('Codex','128000','supplement',t-b,T-n,n-b,'lower',T-t-n+b)
    arr=pd.DataFrame(r);arr.to_csv(dest/'phase9.csv',index=False)
    print(arr.round(2).to_string(index=False))
def short_check():
    a=read(dest/'angles.csv');g=a.query('window=="last"')
    assert len(a)==54 and not a.stop.any() and (a.max_step11<.2).all()
    assert abs(a.turns11-a.archive_turns).max()<.003
    assert (g[g.arm=='base'].outer_hit==g[g.arm=='base'].loss_edge).all()
    for arm in ['switch','history','no12','half']:assert (g[g.arm==arm].outer_hit==-1).all()
    assert np.array_equal(g[g.arm=='no10'].outer_hit.to_numpy()>0,g[g.arm=='no10'].phase.to_numpy()==1)
    cols=['phase','arm','n','first','end','turns11','range_deg','sm_range_deg','outer_hit','outer_end']
    g[cols].to_csv(dest/'last.csv',index=False)
    print('windows',len(a),'max resolution shift',g.groupby(['phase','arm']).turns11.agg(lambda x: np.ptp(x)).max())
if __name__=='__main__':threshold();interaction();short_check()
