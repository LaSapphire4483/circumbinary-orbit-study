"""Compare archived tables with the independent scorer. Preserve any divergence in a residual table."""
from base import *
qa=[]
def probe(tag,x,y,tol=0.):
    x,y=map(np.asarray,(x,y))
    assert x.shape==y.shape,(tag,x.shape,y.shape)
    diff=np.abs(x.astype(float)-y.astype(float))
    qa.append(dict(check=tag,items=diff.size,tolerance=tol,max_residual=diff.max(initial=0),exceedances=(diff>tol).sum()))
def align(x,y,keys):
    x=x.set_index(keys).sort_index();y=y.set_index(keys).sort_index()
    assert x.index.equals(y.index)
    return x,y
def verify(tag,x,y,cols):
    for elem in cols:
        a,b=elem[:2];probe(tag+' '+a,x[a],y[b],elem[2] if len(elem)>2 else 0)
nd=N/'data'
rename={'n_steps_seg':'n','channel':'obs','observer':'obs','filter_P0':'width','method':'clock','return_index':'visit'}
def import_data(path):
    z=read(path).rename(columns=rename)
    if 'arm' in z:z.arm=z.arm.replace({v:k for k,v in arms.items()})
    return z
r=read('B-cadence.csv');k=['arm','n','obs','rate'];kv=k+['width']
s=r.query("team=='N' and arm in ['F','X']")
cc,rc=align(import_data(C/'cadences.csv'),r.query("team=='C'"),kv)
verify('C cadence',cc,rc,[('first','first',1.e-10),('last_exit','last',1.e-10),('returns','returns'),('entries','exits'),('end_deg','end_deg',1.e-6),('peak_deg','peak_deg',1.e-6),('longest_hi_yr','hi_days')][:6])
probe('C longest upper, days',cc.longest_hi_yr*365.25,rc.hi_days,1e-6)
probe('C longest lower, days',cc.longest_lo_yr*365.25,rc.lo_days,1e-6)
p=read('B-events.csv')
xa=import_data(C/'passages.csv');xa.kind=xa.kind.replace({'entry':'first'})
cx,rx=align(xa,p.query('team=="C"'),kv+['kind','right'])
verify('C all passages',cx,rx,[('left','left',1e-10),('before','pre',1e-6),('after','post',1e-6)])
ca,ra=align(import_data(nd/'b1_cadence_convergence.csv'),s[s.width==0],k)
nc=[('first_prev_pos','first_before',1e-10),('first_pos','first',1e-10),('last_exit_pos','last',1e-10),('n_returns','returns'),('longest_inside_days','nominal_days',1.e-5)]
verify('N cadence',ca,ra,nc+[('sign','sign'),('max_margin_inside_deg','depth',1e-6),('end_deg','end_deg',1e-6)])
nn=import_data(nd/'b1_smoothing_summary.csv');nn['width']=nn['filter'].map({'raw_32k':0,'boxcar_1P0':1,'boxcar_5P0':5})
sc,rs=align(nn,s[s.rate==32000],['arm','n','obs','width'])
verify('N smoothing',sc,rs,nc+[('window_samples','points'),('max_margin_inside_deg','depth',1e-6),('mean_dtheta_dt_deg_per_yr','raw_window',1e-6)])
allv=read('B-visits.csv')
cn,rn=align(import_data(nd/'b1_all_events.csv'),allv.query("team=='N' and rate==32000 and width==0"),['arm','n','obs','visit'])
verify('N all dense returns',cn,rn,[('return_pos','back',1e-10),('reexit_pos','exit',1e-10),('duration_days','nominal_days',1.e-6)])
for aa,bb in [('return_prev_pos','back'),('reexit_prev_pos','exit')]:probe('N '+aa,cn[aa],rn[bb]-1./32000,1e-10)
nc1,rr1=align(import_data(nd/'b1_spectrum_summary.csv'),read('B-spectra.csv').query('team=="N"'),['arm','n','obs','rank'])
verify('N FFT',nc1,rr1,[('freq_cyc_per_yr','freq',1e-8),('hann_amp_deg','amp',1e-6),('residual_rms_deg','rms',1e-6)])
bb,bx=align(import_data(nd/'b2_dense_diagnostics.csv'),r.query('team=="N" and arm in ["Y","D"]'),k)
verify('N long dense',bb,bx,[('n_returns','returns'),('first_pos','first'),('sign','sign'),('peak_abs_deg','peak_deg',1e-6),('peak_pos','peak_t'),('end_deg','end_deg',1e-6)])
cs=read('B-clocks.csv')
g1,g2=align(import_data(C/'clocks.csv'),cs.query('team=="C"'),['arm','n','clock'])
verify('C clocks',g1,g2,[('cut','cut'),('T','T'),('sign','sign'),('count','n_returns')])
ne=import_data(nd/'b2_events.csv').set_index(['arm','n']).sort_index()
for meth,name in [('raw','raw'),('velocity','phys_raw'),('median','med3'),('persistent','persist3')]:
    u=cs.query('team=="N" and arm in ["Y","D"] and clock==@meth').set_index(['arm','n']).sort_index()
    verify('N clock '+name,ne,u,[(name,'T'),('cutoff_'+name.replace('phys_',''),'cut')])
    if meth in ('raw','velocity'):
        prefix='phys_' if meth=='velocity' else ''
        verify('N long '+name,ne,u,[(prefix+'n_returns','n_returns'),(prefix+'peak_abs_deg','peak',1e-6),(prefix+'peak_edge','peak_edge'),(prefix+'theta_end_deg','last',1e-6)])
nb=read(nd/'b2_trajectories.csv')
bd=read('B-boundaries.csv')
for a in 'YD':
    for n in grids:
        u=bd.query('team=="N" and arm==@a and n==@n').sort_values('edge')
        probe('N history '+a+str(n),nb[f'{a}_{n//1000}k_deg'],u['can'],1e-6)
    probe('N grid '+a,nb[f'{a}_grid_diff_deg'],abs(nb[f'{a}_96k_deg']-nb[f'{a}_128k_deg']),1e-8)
c=read('B-contrasts.csv')
c1,c2=align(import_data(C/'effects.csv'),c.query('team=="C"'),['n','clock','scope','contrast'])
assert (c1.relation==c2.relation).all() and (c1.segments.astype(str)==c2.segments.astype(str)).all()
for row in read(nd/'b2_extended_effects.csv').itertuples():
    meth={'raw':'raw','phys_raw':'velocity','med3':'median','persist3':'persistent'}[row.clock]
    g=c[(c.team=='N')&(c.scope=='known_FX')&(c.n==row.n_steps_seg)&(c.clock==meth)].set_index('contrast')
    assert (g.cut==row.yd_common_valid_cutoff).all() and row.F_hist==1384 and row.X_hist==1423
    assert row.X_minus_F==int(float(g.loc['X-F','segments'])) and row.Y_minus_F=='>'+str(int(float(g.loc['Y-F','segments']))) and row.D_minus_X=='>'+str(int(float(g.loc['D-X','segments'])))
    assert row.D_minus_Y==row.I_D_minus_Y_minus_XF=='unknown_both_censored' and (g.loc[['D-Y','I'],'relation']=='?').all()
post=read('post-cadence.csv')
joined,re=align(post,r[(r.width==0)&(r.rate==32000)],['team','arm','n','obs'])
probe('post native dense vs all-step counts',joined.returns,re.returns)
t=write('residuals',qa);print('comparisons',len(qa),t['items'].sum(),'exceptions',t.exceedances.sum());print(t[t.exceedances>0].to_string(index=False))
