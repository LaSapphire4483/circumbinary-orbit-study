"""Cross-check published rows against independent archives. No blind inputs."""
from pathlib import Path
import os,json,numpy as np,pandas as pd
os.chdir(Path(__file__).resolve().parent)
D=Path('../neon/data'); C=Path('../codex'); S5=Path('../../stage-5/cross-review')
read=lambda f: pd.read_csv(f,float_precision='round_trip')
p1=lambda name:read(D/('s6_p1_'+name+'.csv'))
p2=lambda name:read(D/('s6_p2_'+name+'.csv'))
def save(d,file):
    d.to_csv(file+'.csv',index=False)
    return d
cfg=json.loads((C/'inputs/v1_calibration.json').read_text())
A=cfg['a_p_res']; H=cfg['t_end']/1500
g=p1('restarted_dense_4pairs')
g['solver']=g.pair.str.rsplit('_',n=1).str[0]
g['sign']=np.where(g.pair.str.contains('minus'),-1,1)
g['computed']=g.dr_rot_au*100/A
assert (abs(g.computed-g.G_pct)<1e-10).all() and ((g.computed>=1)==g.hit_1pct).all()
key=['solver','sign','segment']
q=read(S5/'dense.csv').query('n==64000')
q=g.merge(q,on=key,validate='one_to_one',suffixes=('','_c'))
assert len(q)==len(g)==932
q['diff_pp']=abs(q.computed-q.G_pct_c)
q['same']=(q.computed>=1)==(q.G_pct_c>=1)
q['dt']=abs(q.t_start_yr-q.t)
q['dcut']=abs(q.t_cut_yr-q.cut)
save(q[['pair','segment','computed','G_pct_c','diff_pp','same','dt','dcut']],'compare_windows')
print(q.groupby('pair').agg({'same':'sum','diff_pp':'max','dt':'max','dcut':'max'}))
crit=q.query('solver=="ias15" and sign==-1').merge(read(S5/'dop853.csv')[key+['dop_pct']],on=key)
crit=crit.merge(p1('group4_continuous_critical')[['segment','G_pct']].rename(columns={'G_pct':'continuous'}),on='segment',validate='one_to_one')
crit['cont_pp']=abs(crit.computed-crit.continuous)
crit['dop_pp']=abs(crit.computed-crit.dop_pct)
assert crit.segment.tolist()==[1344]+list(range(1355,1362))
assert ((crit.computed>=1)==(crit.dop_pct>=1)).all() and ((crit.continuous>=1)==(crit.computed>=1)).all()
save(crit[['segment','t_start_yr','t_end_yr','margin_to_unlock_yr','computed','G_pct_c','continuous','dop_pct','cont_pp','dop_pp']],'fourth')
print('4th',crit[['cont_pp','dop_pp']].max().to_dict())
more=p1('group4_sensitivity').merge(crit[['segment','computed']],on='segment')
print('sensitivity',len(more),(abs(more.computed-more.G_pct)).max())
assert ((more.computed>=1)==(more.G_pct>=1)).all()
ctrl=p1('static_dense_control')
print('static',len(ctrl),ctrl.G_pct.max(),ctrl.hit_1pct.sum())
rows=[]
for name,group in g.groupby('pair'):
    a0=group.sort_values('segment')
    assert np.all(np.diff(a0.segment)==1)
    for b in (0,15.5,50,100):
        eligible=(a0.t_cut_yr>a0.t_end_yr+b)
        a=((a0.computed>=1)&eligible).to_numpy()
        three=a[:-4]&a[2:-2]&a[4:]
        five=three&a[1:-3]&a[3:-1]
        rows.append([name,b,eligible.sum(),a.sum(),three.sum(),five.sum()])
buf=save(pd.DataFrame(rows,columns=['pair','buffer','eligible','hit','three','five']),'buffers')
print((buf.set_index('buffer')[['hit','three','five']]>0).groupby(level=0).sum())
# Interventions. There are no raw trajectories for the 48 runs in the Git tree.
r=p2('causal_all_runs')
un='t_unlock_yr'; te='rate_1230_1500'; mid='rate_780_1224'; pre='rate_780_to_unlock'; early='rate_390_774'
B='baseline_4body'; O='target_11to2_w0'; W='target_11to2_w2'; M=O+'p5'
assert not r.duplicated(['arm','rtol','dx_pert_au']).any()
assert (r[un].notna()==(r.outcome=='temporary_capture')).all()
metrics={un:'med_t_unlock_yr',te:'med_rate_1230_1500',mid:'med_rate_780_1224',pre:'med_rate_pre_unlock','rate_0_1500':'med_rate_0_1500'}
def aggregate(keys):
    g=r.groupby(keys)
    return pd.concat([g.size().rename('n_runs'),g[un].count().rename('n_unlocked'),g[list(metrics)+['e_final_raw',early]].median().rename(columns=metrics)],axis=1).reset_index()
by=save(aggregate(['rtol','arm']),'neon_by_tol')
published=p2('causal_arm_medians').sort_values(['rtol','arm']).reset_index(drop=True)
pd.testing.assert_frame_equal(by[published.columns],published,check_exact=False,rtol=2e-12,atol=1e-17)
print(save(aggregate('arm'),'neon_by_arm').iloc[:,[0,1,2,3,8]].to_string(index=False))
d=read(C/'extra/completion/events.csv')
assert (d.raw.notna()==d.smooth.notna()).all()
print('Codex',save(d.groupby('arm').agg(total=('raw','size'),unlocked=('raw','count'),med_unlock=('raw','median'),end_e=('final_e','median'),smooth_end=('final_smooth','median')).reset_index(),'codex_by_arm').to_string(index=False))
for f,keys,val,aa,bb in [(r,['rtol','dx_pert_au'],'e_final_raw',B,O),(d,['seed','n','sign'],'final_e','direct','off'),(d,['seed','n','sign'],'final_smooth','direct','off')]:
    p=f.pivot(index=keys,columns='arm',values=val)
    print(val,'higher off',sum(p[bb]>p[aa]),'of',len(p))
rows=[]
for eps,z in r.groupby('rtol'):
    for col in [early,mid,pre,te,'rate_0_1500']:
        p=z.pivot(index='dx_pert_au',columns='arm',values=col)[[O,M,B,W]]
        u=p.median()
        rows.append([eps,col,len(p),*list(u),u[B]/u[O],u[W]/u[B],(p[B]>p[O]).sum(),(p[W]>p[B]).sum(),(np.diff(p.values,axis=1)>0).all(axis=1).sum()])
growth=save(pd.DataFrame(rows,columns=['tol','window','n','off','half','base','double','base_off','double_base','base_gt_off','double_gt_base','monotonic_pairs']),'growth')
print(growth.iloc[:,[0,1,7,8,9,10,11]].to_string(index=False))
v5=read(S5.parent/'neon/data/s5_part2_p7_crossed_var.csv').query("solver_group=='ias15_eps9' and reset_segs==6")
base=r[r.arm==B]
print('V5')
bands=pd.concat([v5[[early,mid,te]].agg(['min','max']),base[[early,mid,te]].agg(['min','max'])],keys=['ias','rkf'])
print(bands.to_string())
bands.to_csv('v5.csv')
geom=p2('causal_geometry')
p=geom.pivot(index=['rtol','pert'],columns='arm',values='first_G_rot_1pct_yr')[[B,O]].dropna()
p['delay_yr']=p[O]-p[B]; print(save(p.reset_index(),'paired_geometry').to_string(index=False))
print('waves s',sum(json.loads((D/'s6_p2_causal_meta.json').read_text())['wall_waves_sec'].values()))
print('reported reset worst',p2('r1_revisit_resets').rel_diff.max())
print('angles',p2('angles_sensitivity').groupby('W_yr').t_first_11to2_crossing_yr.agg(['min','max']))
