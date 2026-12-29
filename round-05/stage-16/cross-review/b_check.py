"""Cross-check the audit against original programs' frozen readings. No joint fitting."""
from a_check import compare,stats,neon,old
from common import *
def check_B():
    t=read('terms.csv');w=read('windows.csv');s=read('origins.csv')
    info='arm origin rate obs contrast'.split()
    cols='init_val init_signed end_val end_signed peak_val peak_signed peak_at rms_val'.split()
    limits=['over_'+str(i)for i in [1,5,10,30,90]]
    for lbl,archival,ours,j in [('N.terms',neon('b_attribution_summary'),t.query('solver=="N"'),info),
                ('N.windows',neon('b_attribution_windows100'),w.query('solver=="N" and contrast!="source" and obs!="norm_state_dist"'),info+['window']),
                ('N.source',neon('b_origin_swaps'),s.query('solver=="N"'),['arm','hist_steps','fut_steps','rate','obs'])]:
        for angle in [True,False]:
            sel=lambda df:df[(df.rate!='64_dense')&((df.obs!='norm_state_dist')==angle)]
            x,y=sel(archival),sel(ours)
            if not len(x):continue
            compare(lbl+('.angles' if angle else '.state'),x,y,j,{f:f for f in (cols+limits if angle else cols)})
    ang=read('edges.csv');nang=neon('b_edge_trajectories')
    cs=ang.query('solver=="C"')
    compare('C.edges',read(C16/'edges.csv'),cs,['arm','seed','n','t'],dict(canonical='can',velocity='vel'))
    a=ang.query('solver=="N"')
    errs=[]
    for (ar,s0,n),g in a.groupby(['arm','seed','n']):
        x=nang[f'{ar}_{s0}_fut{n//1000}k_can'].to_numpy()
        assert np.array_equal(nang.edge,g.t)
        errs.extend(abs(x-g.can.to_numpy()))
    stats.append(dict(table='N.edges',field='canonical',pairs=len(errs),abs_max=max(errs),bad=sum(x>1e-7 for x in errs)))
    cl=read('clocks.csv');sm=read('observations.csv');run=read('runs.csv')
    assert cl['T'].eq(-1).all()and cl.n_returns.eq(0).all()and cl.sign.eq(0).all()and len(read('transitions.csv'))==0
    assert sm['T'].eq(-1).all() and sm.sign.eq(0).all() and sm.returns.eq(0).all() and sm.exits.eq(0).all()
    assert len(cl)==128 and len(sm)==192 and len(run)==32
    assert read('controls.csv')[['edges','samples','guards']].all().all()
    assert run.steps.sum()==1433600000 and run.native.sum()==8
    assert read('restarts.csv')[['edge_bits','sample_bits']].all().all() and len(read('restarts.csv'))==104
    keys=['arm','seed','n']
    compare('C.clock',read(C16/'clocks.csv'),cl.query('team=="C"'),keys+['clock'],dict(cut='cut',T='T',end='last',sign='sign',returns='n_returns'))
    csm=sm.query('solver=="C" and m>1').copy();csm['clock']=csm.obs+'_'+csm.m.astype(str)
    compare('C.samples',read(C16/'samples.csv'),csm,keys+['clock'],dict(cut='cut',T='T',end='end',peak_after1500='peak',peak_at='at',exits='exits'))
    nev=neon('b_events').rename(columns={'fut_steps':'n'})
    assert nev.raw.eq(-1).all() and nev.med3.eq(-1).all() and nev.persist3.eq(-1).all()and nev.phys_raw.eq(-1).all()
    assert (nev.sign==0).all() and (nev.n_returns+nev.phys_n_returns==0).all()and not nev.crossed.any()
    for clock,cutoff in [('raw','raw'),('median','med3'),('persistent','persist3'),('velocity','raw')]:
        compare('N.clock.'+clock,nev,cl.query('team=="N" and clock==@clock'),keys,{'valid_cutoff_'+cutoff:'cut'})
    compare('N.guards',nev,run.query('solver=="N"'),keys,dict(e_peak_256='e_max',e_peak_edges='edge_e_max',a_max_256='a_max',
            a_min_256='a_min',total_steps='steps',guards='guards',stop_seg='stop',is_native_control='native'))
    for mode,pre in [('canonical',''),('velocity','phys_')]:
        compare('N.'+mode,nev,sm.query('solver=="N" and m==1 and obs==@mode'),keys,
          {pre+'edge_peak_abs_1500_end':'peak',pre+'edge_peak_at':'at',pre+'theta_1500':'start',pre+'theta_1900':'end'})
    dn=neon('b_dense_diagnostics').rename(columns={'fut_steps':'n','rate':'m'})
    compare('N.samples',dn,sm.query('solver=="N" and m>1'),keys+['obs','m'],dict(peak_abs_deg='peak',peak_at='at',end_deg='end',first_pos='T',sign='sign',n_returns='returns'))
    cc=read(C16/'terms.csv').rename(columns={'term':'contrast','producer':'origin'})
    cc['contrast']=cc.contrast.replace({'diagonal':'d-a','grid96':'b-a','grid128':'d-c','seed96':'c-a','seed128':'d-b','I':'I=d-c-b+a'})
    compare('C.terms',cc,t.query('solver=="C" and rate=="1_edge" and obs!="norm_state_dist"'),['arm','origin','obs','contrast'],dict(start='init_signed',end='end_signed',peak='peak_val',peak_at='peak_at',signed_peak='peak_signed',rms='rms_val'))
    cg=read(C16/'gaps.csv')
    traces=ang.query('solver=="C"')
    series={(group,seed,n,tag):g[k].to_numpy() for (group,seed,n),g in traces.groupby(['arm','seed','n'])for tag,k in [('canonical','can'),('velocity','vel')]}
    z=[]
    for row in cg.itertuples():
        def loadtrace(s):
            arm,seed,n=s.split('_');return series[arm,seed,int(n),row.obs]
        lo,hi=map(int,row.window.split('-'));v=(loadtrace(row.right)-loadtrace(row.left))[lo-1500:hi-1499]
        result=dict(left=row.left,right=row.right,obs=row.obs,window=row.window,start=v[0],end=v[-1],peak=abs(v).max(),peak_at=lo+abs(v).argmax(),rms=np.mean(v**2)**.5)
        for h in [1,5,10,30,90]:
            idx=np.flatnonzero(abs(v)>h);result['gt'+str(h)]=lo+idx[0] if len(idx)else -1
        z.append(result)
    compare('C.windows',cg,pd.DataFrame(z),['left','right','obs','window'],{k:k for k in 'start end peak peak_at rms gt1 gt5 gt10 gt30 gt90'.split()})
    val=write('B-residuals',stats)
    print(val.groupby('table').agg(dict(pairs='sum',abs_max='max',bad='sum')))
    print(val[val.bad>0].to_string(index=False))
if __name__=='__main__':check_B()
