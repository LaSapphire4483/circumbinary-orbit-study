"""Recompute paired comparisons from existing archives with only the common frozen R04 classifier."""
import numpy as np,pandas as pd,json,hashlib,os,sys
from pathlib import Path
from scipy.stats import binomtest
r=Path(os.getenv('REPO','../project-r05'))
n=r/'round-05/stage-2/neon'
d=n/'data'
p=Path(os.getenv('CODEX','../private-stage2'))
v=p/'V1'
sys.path.insert(0,str((p/'V1/archive/round-04/src').resolve()))
from common_r4 import classify_evection_r4,evection_reference_scales
def digest(f):return hashlib.sha256(f.read_bytes()).hexdigest()
for base,manifest in [(r,n/'seal_prereg.txt'),(r,n/'seal_v1_ode.txt'),(r,n/'seal_final.txt'),(p,p/'MANIFEST.sha256'),(v,v/'models.sha256')]:
    rows=[line.split(None,1) for line in manifest.read_text().splitlines() if not line.startswith('#')]
    assert all(digest(base/f)==h for h,f in rows)
    print(manifest.name,len(rows),digest(manifest))
assert digest(p/'seal.txt') in (n.parent/'README.md').read_text()
def read(f):return pd.read_csv(f,float_precision='round_trip')
def V(s):return read(d/('v1_'+s+'.csv'))
t=V('16phase_initial_states').sort_values('phase_idx')
a=read(v/'models/phases.csv').sort_values('phase')
assert np.array_equal(t.iloc[:,1:5].values,a.iloc[:,1:5].values)
q=t.iloc[:,10:26].to_numpy().reshape(16,4,4)
u=np.load(v/'models/starts.npy')
dx=abs((u-u[:,0:1])-(q-q[:,0:1]))
print('max relative-state differences',dx.max(axis=(0,1)))
assert dx.max()<1e-12
g=V('2d_surface').sort_values(['a_b','e_free'])
h=read(v/'models/grid.csv').sort_values(['a_b','e_free'])
for s in ['a_b','e_free','w_4b','res_e']:
    print(s,np.nanmax(abs(g[s].values-h[s].values)))
    assert np.allclose(g[s],h[s],rtol=0,atol=1e-10,equal_nan=True)
c=json.loads((v/'models/cal.json').read_text())
k=json.loads((d/'v1_calibration.json').read_text())
assert all(c[key]==k[key] for key in c)
scale=evection_reference_scales(.03,4.,a_b_res=.1)
def test(o,stride=1):
    b=.1*(o['a_b']/c['ab_res_4b_mean'])**(.5*c['dlnw_dlnab_4b'])
    arr=[x[::stride] for x in (o['t_yr'],o['X'],o['Y'],b)]
    return classify_evection_r4(*arr,scale,c['t_in'],c['t_res'])
s=read(v/'scored.csv').set_index(['model','phase'])
records=[]
for row in pd.concat([V('ode_predictions'),V('4body_16phase'),V('convergence')]).itertuples():
    i=row.phase_idx; tag=row.model[:2]
    extra=row.model_role=='convergence_check'
    if tag not in ['M0','M2','M4'] and not extra:continue
    path=f'v1_conv_p{i}_{row.model}' if extra else f'v1_{row.model if tag!="M4" else "M4"}_p{i}'
    o=np.load(d/f'timeseries/{path}.npz',allow_pickle=False)
    cl=test(o)
    assert cl['outcome']==row.outcome and abs(cl['e_final']-row.e_final)<1e-12
    assert abs(o['t_yr'][-1]-c['t_end'])<.001 and np.all(np.diff(o['t_yr'])>0)
    if extra:
        print('variant',i,row.model,len(o['X']),row.outcome,'501',test(o,(len(o['X'])-1)//500)['outcome'])
        continue
    z=s.loc[tag,i]
    records.append(dict(phase=i,model=tag,neon_label=row.outcome,codex_label=z.label,neon_end=row.e_final,codex_end=z.end,abs_gap=abs(row.e_final-z.end),neon_max=row.e_max,codex_max=z.peak))
f=pd.DataFrame(records).sort_values(['model','phase'])
assert len(f)==48 and (f.neon_label==f.codex_label).all()
f.to_csv('paired.csv',index=False)
print('Primary comparisons')
print(f.groupby('model').agg({'neon_end':'mean','codex_end':'mean','abs_gap':['mean','max'],'neon_max':'mean','codex_max':'mean'}))
for team in ['neon','codex']:
    tab=f.pivot(index='phase',columns='model',values=team+'_end')
    y=f.pivot(index='phase',columns='model',values=team+'_label').eq('sustained_capture')
    diff=tab.M2-tab.M4
    print(team,'sustained',y.sum().to_dict(),'mean gap',diff.mean(),'MAE',diff.abs().mean(),'two-sided p',binomtest((~y.M2&y.M4).sum(),(y.M2!=y.M4).sum()).pvalue)
x=read(d/'i2_part3_psi_phase_sweep.csv')
print(x.groupby(['radius_label','e_target'])[['C_J_0','a_g_288yr','e_free_288yr','w_fft_hann']].agg(lambda s: np.ptp(s.values)).to_string())
re=read(d/'i2_part1_state_replay.csv')
for seed,dd in re.groupby('seed'):
    for subset in [dd,dd[dd.t_win_yr>=99]]:
        w=subset[['w_fft_hann','w_fft_rect','w_unw_ols','w_phasor_fit']]
        print(seed,'windows',subset.t_win_yr.unique(),w.min().min(),w.max().max(),'range',w.max().max()-w.min().min())
o=np.load(d/'timeseries/i2_migrating_p0_psi_zoom.npz')
psi=o['psi_zoom_unw_deg']
print('I2 turns',(psi[-1]-psi[0])/360)
print('smoothed deviations >=5%',sum(V('convergence_comparison').rel_diff_sm_unpad_pct>=5))
