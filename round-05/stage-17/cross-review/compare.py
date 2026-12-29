"""One-to-one joins to the archived tables, after reading the states independently."""
from common import *
out=[]
def check(label,d,o,keys,cols):
    m=d.merge(o,on=keys,suffixes=['','_old'],validate='1:1')
    assert len(m)==len(d)==len(o),(label,len(d),len(o),len(m))
    for c in cols.split():
        a=m[c];b=m[c+'_old']
        ix=np.argmax(abs(a-b))
        out.append(dict(table=label,field=c,n=len(m),max_abs=max(abs(a-b)),at=','.join(str(m.loc[ix,k])for k in keys),here=a.iloc[ix],archive=b.iloc[ix]))
a=pd.concat([read(Q/f)for f in ['clocks.csv','dense.csv']])
c=read(C17/'clocks.csv').query('study=="B1"').copy()
c.clock=c.clock.replace(dict(canonical='raw',velocity='phys_raw',first3='persist3',median3='med3',canonical_64='can64',canonical_256='can256',velocity_64='vel64',velocity_256='vel256'))
assert not c.exits.any() and not c.returns.any() and c.censored.all() and (c['first']==-1).all()
check('B1/C',a[a.team=='C'],c.rename(columns={'peak_at':'at','final':'end'}),['id','clock'],'cut peak at end')
p=read(N17/'data/b1_dense_diagnostics.csv')
p['clock']=p.obs.replace(dict(canonical='can',velocity='vel'))+p.samples_per_seg.astype(str)
e=pd.concat([read(N17/'data/b1_events.csv'),p])
assert not e.crossed.any() and not e.n_returns.any() and not e.n_reexits.any() and (e.direction=='none').all()
check('B1/N',a[a.team=='N'],e.rename(columns={'job_id':'id','peak_abs_deg':'peak','peak_seg':'at','final_deg':'end','valid_last_seg':'cut'}),['id','clock'],'cut peak at end')
r=read(Q/'response.csv');keys=['seed','source','n','eps','t'];nf={'edge':'t','steps_per_seg':'n','epsilon':'eps'}
check('B2/C',r[r.team=='C'],read(C17/'gains.csv').query('model=="Y"').rename(columns={'sigma':'sigma1','rel_res':'res'}),keys,'S G A sigma1 mid res')
check('B2/N',r[r.team=='N'],read(N17/'data/b2_response_all_edges.csv').rename(columns=dict(**nf,S_rms_gain='S',G_dir_gain='G',A_dir_factor='A',sigma_max='sigma1',sigma_min='sigma4',sigma_2='sigma2',sigma_3='sigma3',max_axis_mid_ratio='mid',recon_residual='res',det_M='det')),keys,'S G A sigma1 sigma2 sigma3 sigma4 mid res det')
x=read(Q/'matrices.csv')
check('M/C',x[x.team=='C'],read(C17/'matrices.csv').query('model=="Y"'),keys,' '.join(x.columns[6:]))
check('SVD/N',r.query('team=="N" and t==1740'),read(N17/'data/b2_svd_diagnostic.csv').rename(columns=dict(**nf,proj_1='proj1',G_from_svd='G',det_M='det')),keys[:-1],'proj1 G det')
check('window/N',read(Q/'response_windows.csv').query('team=="N"'),read(N17/'data/b2_window_rms_256.csv').rename(columns=dict(**nf,S_rms_1720_1740_256='S',G_rms_1720_1740_256='G',A_rms_ratio_256='A',Delta_rms_256='D',recon_rms_residual_256='res')),keys[:-1],'S G A D res')
check('dense/C',read(Q/'response_dense.csv.gz').query('team=="C"'),read(C17/'dense_gains.csv.gz').rename(columns={'rel_res':'res'}),keys,'S G A mid res')
co=read(Q/'contrasts.csv').query('effect!="solver"').copy()
co['contrast']=[e+(str(int(f)//1000) if e=='source' else f) for e,f in zip(co.effect,co.other)]
z=read(C17/'contrasts.csv');z=z[z.contrast.isin(co.contrast.unique())].copy()
z['window']=z.window.replace({'early':'first20'})
kw=['seed','epoch','contrast','window']
fields='can can_rms theta_end velocity d_peak d_rms d1 da devec ml over1 over5 over10 over30 over90'
check('pairs/C',co.query('fixed=="C"'),z.rename(columns=dict(can_peak='can',can_end='theta_end',vel_peak='velocity',d_end='d1',da_peak='da',decvec_peak='devec',dl_short_peak='ml')),kw,fields)
z=read(N17/'data/b1_contrasts.csv').rename(columns={'start_seg':'epoch'})
z['contrast']=[('source'+str(int(f.split('_')[1])//1000)) if f.startswith('grid') else ('grid'+f[-1]) for f in z.fixed_factor]
# Neon only stores one copy of [1800,1900] per contrast at 1800, or possibly two.
z['window']=np.where(z.w_end-z.w_start==20,'first20',np.where(z.w_start==z.epoch,'full','common'))
co=co.query('fixed=="N"').copy()
if len(z)<len(co):co=co[~((co.epoch==1800)&(co.window=='common'))]
if len(z)>len(co):z=z[z.contrast_type.isin(['step_count_128k_minus_96k','handoff_source_C_minus_N'])]
if z.duplicated(kw).any():z.loc[z.duplicated(kw),'window']='common'
cols=dict(peak_abs_dth_can_deg='can',rms_dth_can_edge_deg='can_rms',end_dth_can_deg='theta_end',peak_abs_dth_phys_deg='velocity',peak_d4_norm='d_peak',rms_d4_edge='d_rms',end_d4_norm='d1',peak_abs_da_au='da',peak_de_vec='devec',peak_abs_dlam_p_deg='ml',rms_d4_256='d256_rms',peak_d4_256='d256_peak',peak_abs_dth_can_256_deg='can256')
cols.update({f'first_gt_{n}deg_edge':f'over{n}' for n in [1,5,10,30,90]})
check('pairs/N',co,z.rename(columns=cols),kw,fields+' can256 d256_rms d256_peak')
out=write('table_audit',out)
print(out.groupby('table').agg({'n':'max','max_abs':'max'}));print(out.query('max_abs>1e-7').to_string(index=False))
