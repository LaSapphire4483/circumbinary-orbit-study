"""Check both midpoint conventions, phase-A/B tables, report transcriptions and the scope of the old-column error claim."""
from compare import *
def checks():
    nd=ntable('b_pairs_edges').set_index(['n','center','direction','power','edge']).sort_index()
    ne=ntable('b_pairs_1740').set_index(['n','center','direction','power'])
    data=[];d=tab('display_audit');fix=[]
    for n in grids:
        tr=rawtr('N',n)
        for p in pairs.itertuples():
            lo,hi,x=[tr[i][::256]for i in (p.minus//32,p.plus//32,p.center*33)]
            gap=norm((hi-lo)/scale)
            m1=2*norm(((hi+lo)*.5-x)/scale)/gap
            m2=norm(((hi-x)+(lo-x))/scale)/gap
            k=n,p.center,p.direction,p.power
            a=nd.loc[k];b=ne.loc[k]
            assert np.max(abs(m1-a.mid_ratio.values))<1e-14 and abs(m1[-1]-b.mid_1740)<1e-14
            assert np.array_equal(m1<=.1,m2<=.1)
            assert abs(rms(a.G.values)-b.G_rms_edge_incl21)<1.e-9 and abs(rms(a.G.values[1:])-b.G_rms_edge_right20)<1.e-9
            data.append(dict(center=p.center,seed=p.seed,source=p.source,n=n,direction=p.direction,power=p.power,mid_N=m1[-1],mid_subtract_first=m2[-1],max_abs_order=abs(m1-m2).max(),max_order_at=1720+abs(m1-m2).argmax(),min_signal=gap.min()))
            if n!=128000 or p.source!='C' or p.power!=8:continue
            v=d[(d.field=='mid_1740') & (d.reference==b.mid_1740)]
            assert len(v)==2 and v.printed.nunique()==1 and v.consistent.nunique()==1
            if v.consistent.all():continue
            fix.append(dict(seed=p.seed,source=p.source,direction=p.direction,n=n,power=p.power,zh_line=v[v.lang=='zh'].line.item(),en_line=v[v.lang=='en'].line.item(),
                printed=v.printed.iloc[0],sealed_csv=b.mid_1740,raw_N=m1[-1],raw_subtract_first=m2[-1],replacement=f'{m1[-1]:.2e}',passes=m1[-1]<=.10))
    assert len(fix)==8
    print(write('report_fixes',fix).to_string(index=False))
    f=write('midpoint',data);print(f.max_abs_order.max())
    e=tab('a_comparison')
    print(e.assign(improves=e.E<e.E_old).groupby(['team','power']).improves.sum())
    n=tab('orbital').query('t==1740')
    print(n.groupby('team')[['longitude','canonical','velocity','da','devec']].agg(lambda x:abs(x).max()))
    print(ntable('b_quality_gates').max_mid_1740.agg(['min','max']))
    print('Neon b_initial: ',ntable('b_initial_pair_checks').abs_da_residual.agg(['min','max']))
    a=tab('matrix_check')
    a['absolute_error']=a.newG*a.err_planned
    print(write('axis_errors',a.groupby(['team','seed','power','direction']).agg(max_rel=('err_planned','max'),min_abs=('absolute_error','min'),max_abs=('absolute_error','max')).reset_index()).query("seed=='N96' and team=='N' and power==7"))
    rr=tab('response');g=tab('gates')
    w=write('unresolved',g.query('not eligible or direct_E_max>0.20').copy())
    z=tab('matched');assert len(z[z.t==1740])==128 and z[z.t.isin([0,1740])].common.all()
    print('actual gap',rr.query("t==1730 and center==2 and n==128000 and power==7 and direction=='direct'")[['team','actual_gain','G','mid','E']])
    print('old-matrix sensitivity to input rounding',abs(a.err_planned-a.err_realized).max())
    print('gains',rr.query('t==1740').groupby(['team','seed','direction']).G.agg(['min','max']))
    print('worst paired h relative to target',abs(tab('initial').h/(2*10.**-tab('initial').power)-1).max())
    print('small offset min RMS & max midpoint',tab('kepler').groupby('direction').G.agg(['min','max']))
    print('early',rr.query("t==1730 and direction=='direct'").groupby(['team','source'])[['actual_gain','G']].agg(['min','max']))
    print('flags',tab('superposition').groupby(['team','resolved']).error.agg(['size','max']))
    print('direct cancellation angle',tab('superposition').query('direction=="direct" and t==1740').groupby(['seed','source','team']).angle.agg(['min','max']))
    print('min residual over components',tab('superposition').query('t==1740').groupby(['team']).error.min())
    print('min/max N96 direct relative G between provider starts')
    zz=rr.query('seed=="N96" and direction=="direct" and t==1740').pivot(index=['team','n','power'],columns='source',values='G')
    print(zz.N/zz.C)
if __name__=='__main__':checks()
