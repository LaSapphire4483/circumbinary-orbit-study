from readout import *
import math,json
def seed_angles(side,arm,seed,n):
    x,_=old16(side,arm,seed,n)
    return unwrap(obs(x,q[200:])[0],initial(seed,arm)['can'][-1])
def auditA():
    anchors=read(N17/'data/a1_window_table.csv')
    table=[];angles=[];detail=[]
    dif={}
    for s,n in product(seeds,grids):
        a,b=[old16(side,'Y',s,n) for side in 'CN']
        pre=(a[0]-b[0])/scale;den=(a[1]-b[1])/scale
        dif[s,n]=(pre,den)
        x,y=[seed_angles(side,'Y',s,n)for side in 'CN'];j=np.argmax(abs(x-y))
        angles.append(dict(seed=s,n=n,c1884=x[384],n1884=y[384],d1884=abs(x[384]-y[384]),peak=abs(x[j]-y[j]),at=j+1500))
        for i,d in enumerate(pre):detail.append(dict(seed=s,n=n,t=1500+i,d=norm(d),dr=norm(d[:2]),dp=norm(d[2:])))
    df=write('A_edges',detail)
    t0=read(N17/'data/a1_edges_d.csv').sort_values(['steps_per_seg','edge'])
    for s in seeds:
        for col in ['d','dr','dp']:
            assert np.allclose(df[df.seed==s][col],t0[col+'_'+s],rtol=1.e-12,atol=1.e-15)
    for z in anchors.itertuples():
        key=dict(n=z.steps_per_seg,region=z.region,cadence=z.cadence,stat=z.stat)
        for s in seeds:
            e,u=dif[s,z.steps_per_seg]
            if z.region.startswith('edge_'):y=e[[int(z.region[-4:])-1500]]
            else:
                i,j=[int(x)-1500 for x in z.region.split('-')]
                if z.cadence.startswith('edges'):y=e[i+int('right' in z.cadence):j+1]
                else:
                    m=int(z.cadence.split('_')[0]);y=u[i:j,256//m-1::256//m,:].reshape(-1,4)
            assert len(y)==z.n_pts
            for v,k in [(y,'d'),(y[:,:2],'dr'),(y[:,2:],'dp')]:
                d=norm(v);key[k+'_'+s]=(np.median(d) if z.stat=='median' else rms(d))
        for k in ['d','dr','dp']:key['ratio_'+k]=key[k+'_C128']/key[k+'_N96']
        for k in list(key)[4:]:assert abs(key[k]-getattr(z,k))<1.e-10
        table.append(key)
    write('A_windows',table)
    print(write('A_angles',angles).to_string(index=False))
    p4=[]
    for team,s in product('CN',['C96','C128','N96','N128']):
        v=dict(team=team,seed=s)
        for arm in 'YD':
            a,b=[seed_angles(team,arm,s,n)for n in grids];gap=abs(a-b)
            v[arm]=gap.max();v[arm+'_peak']=gap.argmax()+1500;v[arm+'_over10']=first(np.arange(1500,1901),gap>10)
        v['passed']=v['Y_over10']!=-1 and (v['D_over10']==-1 or v['Y_over10']<v['D_over10'])
        p4.append(v)
    a=write('A_p4',p4);p4n=read(N17/'data/a2_p4_audit.csv')
    for row in a.itertuples():
        z=p4n[(p4n.solver==row.team)&(p4n.seed==row.seed)].iloc[0]
        for arm in 'YD':
            assert abs(float(z[arm+'_peak_gap_deg'])-getattr(row,arm))<1e-7
            assert z[arm+'_first_gt_10deg_edge']==getattr(row,arm+'_over10')
    print('P4',a.groupby('team').passed.sum().to_dict())
    pairs=[];off=[]
    for arm,n,h in product('YD',grids,[8,7]):
        by={}
        for side in 'CN':
            f=(B16/f'codex/supplement/pair_{arm}_{n}_{h}.npz' if side=='C' else N17/f'data/a3_rk8_states/a3_neon_rk8_pair_{arm}_{n}_{h}.npz')
            with load(f)as w:v=w['edges']
            assert v.shape==(21,4,4) and np.isfinite(v).all()
            center=old16(side,arm,'C128',n)[0][:21]
            by[side]=v[0]
            for k,lab in [(0,'position'),(2,'momentum')]:
                u=v[:,k].astype(np.longdouble);t=v[:,k+1].astype(np.longdouble)
                gap=norm((u-t)/scale);mid=norm(((u-center)+(t-center))/scale)/gap
                assert abs(gap[0]*10**h/2-1)<1.e-6
                for j in range(21):pairs.append(dict(team=side,arm=arm,n=n,power=h,axis=lab,edge=1500+j,gain=float(gap[j]/gap[0]),mid=float(mid[j])))
        assert equal(by['C'],by['N'])
    p=write('A_pairs',pairs);e=p[p.edge==1520];ref=read(N17/'data/a3_p5_all_edges.csv')
    for r in p.itertuples():
        y=ref[(ref.evidence_layer.str.startswith('L1' if r.team=='C'else 'L3'))&(ref.arm==r.arm)&(ref.steps_per_seg==r.n)&(ref.power==r.power)&(ref.edge==r.edge)&(ref.axis==('radial_mom' if r.axis=='momentum'else 'radial_pos'))].iloc[0]
        off.append(dict(team=r.team,edge=r.edge,gain_rel=abs(r.gain/y.gain_G-1),mid=abs(r.mid-y.midpoint_ratio)))
    print('A3 table check',write('A_pair_table_residuals',off)[['gain_rel','mid']].max().to_dict())
    print(e.groupby(['team','axis','arm']).agg({'gain':['min','max'],'mid':'max'}))
    v=e.pivot(index=['arm','axis','power','n'],columns='team',values='gain')
    print('A3 across solvers',abs(v.N/v.C-1).max())
    coarse=read(B16/'neon/data/a1_all_transitions_32k.csv').query('team=="C" and arm=="X" and n_steps_seg==128000 and obs=="velocity"').sort_values('lower_days').iloc[-1]
    fine=read(B16/'neon/data/a3_everystep_x_summary.csv').query('team=="C" and n_steps_seg==128000 and obs=="velocity"').iloc[0]
    lo=(coarse.last_in-coarse.first_in)*H*365.25;hi=(coarse.next_out-coarse.prev_out)*H*365.25
    val=math.sqrt(4*math.pi**2/.3);refper=P0*365.25
    assert lo<refper<hi and fine.longest_upper_days<refper
    assert json.loads((B16/'neon/data/b_setup_checks.json').read_text())['norm_v_scale_au_per_yr']==val==scale[2]
    print(write('A_corrections',[dict(case=lab,low=l,high=h,reference=r,margin_minutes=(r-h)*1440 if lab!='scale'else None) for lab,l,h,r in [('32k',lo,hi,refper),('steps',fine.longest_lower_days,fine.longest_upper_days,refper),('scale',val,val,11.471589)]]).to_string(index=False))
if __name__=='__main__':auditA()
