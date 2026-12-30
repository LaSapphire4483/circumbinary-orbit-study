from common import *
rows=[]
def test(label,a,b,key,pairs):
    if 'epoch'in b:b=b.rename(columns={'epoch':'window'})
    if 'window'in b:b['window']=b.window.astype(str).replace({'all':'full','late_1735_1740':'late','full_5120':'full'})
    if 'window'in b:b=b[b.window!='early']
    a=a.set_index(key);b=b.set_index(key)
    assert b.index.is_unique and a.index.is_unique
    a=a.loc[b.index]
    for duo in pairs.split():
        v=duo.split('/')
        src=a[v[0]].astype(float);pub=b[v[-1]].astype(float)
        diff=abs(pub-src)
        rows.append(dict(table=label,N=len(b),metric=v[-1],source=v[0],maxabs=diff.max(),scaled=(diff/(1+abs(src))).max(),missing=sum(pub.isna()!=src.isna())))
g,h,s=[read('B2_'+k+'.csv')for k in ('geometry','strength','split')]
k=['center','n','window']
for suffix in ['edges','metrics']:
    a=sz('b2_strength_'+suffix).rename(columns={'lam_tag':'model'})
    test('N_geom_'+suffix,g[g.team=='N'],a,k+['model'],'A/a1 B/b1 q offset/dev_180_deg T/proj2_T N/proj2_N G/G_D rho near/rho_le_0p02 phase/phase_dom_ge_0p90')
for suffix in ['edges','decomp']:
    a=sz('b2_twopath_'+suffix).rename(columns={'path_r':'r'})
    test('N_paths_'+suffix,s[s.team=='N'],a,k+['r'],'A_E_rms/norm_EA_rms A_P_rms/norm_PA_rms B_E_rms/norm_EB_rms B_P_rms/norm_PB_rms A_vr/vec_closure_A B_vr/vec_closure_B A_E/dlnA_E A_P/dlnA_P B_E/dlnB_E B_P/dlnB_P E/dq_E P/dq_P dq/dq_net err/scal_closure_abs good/passes_closure_gates')
test('N_mid',h[h.team=='N'],sz('b2_strength_midpoint'),k,'q0/q_0 half/q_05 q1/q_1 dq/dq_1_minus_0 mid/mid_dev relative/abs_mid_dev_over_abs_dq progress/frac_progress_at_05 between/between_endpoints')
test('C_geom',g[g.team=='C'],read(P/'geometry.csv').replace({'Y':'L0','Half':'L05','Yminus10':'L1'}),k+['model'],'A B q offset/dev_deg T/phaseA N/phaseB G rho near phase')
test('C_paths',s[s.team=='C'],read(P/'paths.csv'),k+['r'],'A_E A_P B_E B_P E P dq/delta err/scalar_error')
test('C_mid',h[h.team=='C'],read(P/'strength.csv'),k,'q0/base half q1/off dq mid relative/mid_rel between')
t=read('B1_timing.csv');a=sz('b1_trough_formation').rename(columns={'provider':'source','steps_per_seg_grid':'rate'})
keys=['source','n','rate']
test('N_timing',t[t.team=='N'],a,keys,'epoch/t_min G/G_min prev/G_min_left next/G_min_right crossings/n_d_brackets tleft/t_br_L tright/t_br_R nearG/G_near lo/lag_sample_lo_days hi/lag_sample_hi_days lower/lag_nbr_lo_days upper/lag_nbr_hi_days')
test('N_twin',t[(t.team=='N')&(t.source=='N')],a[a.source=='N'],keys,'peakG/G_peak strict/peak_strict separated/separated_ge_1pct')
b=read(P/'timing.csv');b=b[b.rate>=32000]
test('C_timing',t[t.team=='C'],b,keys,'epoch/time G tleft/left tright/right nearG/near_G lo/lag_min hi/lag_max lower/lag_lo upper/lag_hi peakG/peak_G separated')
df=save('table_audit',rows)
print(df.groupby('table')[['N','maxabs','scaled','missing']].max())
print(df.query('scaled>1e-8 or missing>0').to_string(index=False))
