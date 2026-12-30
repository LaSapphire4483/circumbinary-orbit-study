"""Compare remeasurements against reported machine-readable data."""
from support import *
counts=[]
def compare(path,ours,index,columns,atol=3e-11,rtol=1e-9):
    theirs=read(path)
    for df in (ours,theirs):
        if 'window' in index:df['window']=df.window.astype(str)
        if 'epoch' in index:df['epoch']=df.epoch.astype(str)
    x=ours.set_index(index);y=theirs.set_index(index)
    assert not y.index.duplicated().any() and not x.index.duplicated().any(),path
    x=x.loc[y.index]
    for k,t in columns.items():
        a=x[k].to_numpy(float);b=y[t].to_numpy(float)
        err=abs(a-b)
        counts.append(dict(table=path.name,our_field=k,reported=t,n=len(a),max_abs=np.nanmax(err),unmatched=int((~np.isclose(a,b,rtol=rtol,atol=atol,equal_nan=True)).sum())))
def ident(fields):return dict(zip(fields.split(),fields.split()))
d=read('B_geometry.csv');ck=['model','center','n'];sk=ck+['window']
C=d[d.team.isin(['C','K'])].copy();N=d[d.team=='N'].copy()
compare(CO/'metrics.csv',C,sk,ident('A B G rho phase_T phase_N sv_ratio length_share sigma_hi sigma_lo'))
ep={'1730':'1730','1740':'1740','late':'late_1735_1740','all':'full_5120'}
N['epoch']=N.window.map(ep)
nt=dict(A='norm_A',B='norm_B',net='norm_ApB',rho='rho',length_share='share_mag',phase_T='proj2_T',phase_N='proj2_N',sigma_hi='sigma1_TN',sigma_lo='sigma2_TN',G_flip='norm_flip',G_turn='norm_turn',near='near_cancel_0p02',phase='phase_dom_0p90')
compare(ND/'b2_geometry_summary.csv',N[N.epoch.notna()].copy(),ck+['epoch'],nt)
K=d[d.team=='K'].copy();K['epoch']=K.window.map(ep)
compare(ND/'b2_kepler_control.csv',K[K.epoch.notna()].copy(),['center','epoch'],nt,atol=2e-8,rtol=5e-7)
N['epoch']=N.window.map(dict(ep,all='rms5120'))
compare(ND/'b_variational_quality.csv',N[N.epoch.notna()].copy(),ck+['epoch'],dict(G='G_xi',sym='symp_defect_max',cond='cond_M_max',column='col_vs_Mv_rel',grid='grid_96k_vs_128k_rel',quality='qualified'),rtol=1e-5,atol=2e-9)
NEd=N[N.window.str.isdigit()].copy();NEd['edge']=NEd.window.astype(int)
compare(ND/'b2_geometry_edges.csv',NEd,ck+['edge'],nt)
ft=read('B_splits.csv')
compare(CO/'transfer.csv',ft[ft.team!='N'].copy(),ck,dict(c0='c0',early='c_early',late='c_late',fit='c_fit_over_zero',Y_weight='yweight_over_zero',best='min_over_zero'))
compare(ND/'b3_timesplit_fit.csv',ft[ft.team=='N'].copy(),ck,dict(c0='c0',early='c_star_early',late='c_late_opt',fit='ratio_cstar_over_0',Y_weight='ratio_Yweight_over_0',best='ratio_opt_over_0',Rneg='rms_late_negc0',R0='rms_late_0',Rorig='rms_late_c0',passes='pass_transfer_0p05'))
a=read('B_intervention.csv')
compare(ND/'b3_y_vs_y10_paired.csv',a[(a.team=='N')&(a.window=='1740')].copy(),['center','n'],dict(baseline='base_disp_norm_1740',map_rel='dM_rel_1740',G_ratio='G_direct_Y10_over_Y',rho_ratio='rho_Y10_over_Y'))
e=read('B_episodes.csv')
compare(CO/'episodes.csv',e[(e.team=='C')&(e.per_segment==256)].copy(),ck+['index'],dict(entry='enter',last='last',exit='exit',samples='count'))
tm=read('B_timing.csv');tm['cadence']=tm.per_segment.map({1:'edges_1',256:'dense_256'})
compare(ND/'b2_timing_rho002.csv',tm[tm.team=='N'].copy(),ck+['cadence'],dict(count='n_samples_le_0p02',first='first_t_le_0p02',exits='n_exits',reentries='n_reentries',longest='longest_run_samples'))
short=[]
for r in read(ND/'b2_timing_rho002.csv').itertuples():
    rows=e[(e.team=='N')&(e.center==r.center)&(e.model==r.model)&(e.n==r.n)&(e.per_segment==(256 if r.cadence=='dense_256' else 1))]
    for s,x in ((r.exits_t,rows.exit.dropna()),(r.reentries_t,rows.entry.iloc[1:])):
        if pd.isna(s):assert len(x)==0
        else:
            tx=[float(q)for q in s.split(';')]
            np.testing.assert_allclose(x.iloc[:len(tx)],tx,atol=5.1e-6,rtol=0)
            if len(tx)<len(x):short.append(dict(model=r.model,j=r.center,n=r.n,kind='exit' if x.name=='exit' else 'reentry',listed=len(tx),actual=len(x)))
save('truncated_events',short);print('Truncated event lists',len(short))
for m,j,k in product(models,range(4),[1,256]):
    b=e[(e.model==m)&(e.center==j)&(e.per_segment==k)]
    x=[r[['entry','last','exit']].to_numpy()for _,r in b.groupby(['team','n'])]
    assert len(x)==4 and all(np.array_equal(z,x[0],equal_nan=True) for z in x)
p=read('B_dips.csv');p['cadence_per_seg']=p.cadence
compare(ND/'b1_trough_cadences.csv',p[p.team=='N'].copy(),['center','n','cadence_per_seg'],dict(minimum='t_min',Gmin='G_min_xi',separated='sec1_t',G_separated='sec1_G',M8='G_at_min_Mv_real8',M7='G_at_min_Mv_real7'))
u=read('B_decomp.csv');u['epoch']=u.window.replace({'all':'rms5120'})
for power in (7,8):
    r=u[(u.team=='N')&(u.power==power)].copy()
    compare(ND/'b1_1730_1740_decompose.csv',r,['center','n','epoch'],dict(G='G_xi_planned',Mreal='G_M_vreal'+str(power),fd='G_fd_1e'+str(power),gap='G_actual_gap',Ecol='E_xi_vs_actual'))
wide=read('posthoc_wide.csv');wide['t']=wide.epoch
compare(CO/'supplement/comparison.csv',wide,['center','n','t','power'],dict(G_wide='G_wide',G_real='G_realized',old_error='old_error',wide_error='wide_error',mid='mid'),atol=1e-8)
z=save('audit_tables',counts)
print('Checks',len(z),'cells',z.n.sum())
assert z.unmatched.sum()==8 and z[z.unmatched>0].our_field.tolist()==['G_ratio']
print('The eight G ratios use the recombined net vector. See gain_definition.csv and consensus.py for matched definitions.')
print(z[z.unmatched>0].to_string(index=False))
print('Timing intervals C/N cross-grid exact',len(e))
print('Primary maxima')
for sl in (['1740','late'],['1730'],['all']):
    b=d[d.window.isin(sl)&(d.team!='K')]
    print(sl,b.groupby('team')[['grid','column','cond','sym']].max().to_string())
b=u[(u.center>=2)&(u.window=='1740')].copy()
b['relative_gain_mismatch']=abs(b.fd/b.G-1);print('1740',b.groupby(['team','n']).relative_gain_mismatch.max())
print('extended',wide.groupby(['center','epoch']).agg({'G_wide':['min','max'],'mid':'max','wide_error':'max'}))
assert (wide.old_error>wide.wide_error).all()
