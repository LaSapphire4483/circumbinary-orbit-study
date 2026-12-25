"""Report every index, preserve disrupted tracks, and use the frozen Round 04 classifier."""
import sys,hashlib,json
import numpy as np,pandas as pd
from pathlib import Path
from scipy.stats import binomtest
from direct import rates
sys.path.insert(0,str(Path('archive/round-04/src').resolve()))
from common_r4 import classify_evection_r4,evection_reference_scales,wilson_ci
for line in Path('models.sha256').read_text().splitlines():
    dig,p=line.split()
    assert hashlib.sha256(Path(p).read_bytes()).hexdigest()==dig
sm=pd.read_csv('models/predictions.csv')
ph=pd.read_csv('models/phases.csv')
sc=evection_reference_scales(.03,4.,a_b_res=.1)
c=json.loads(Path('models/cal.json').read_text());T=c['t_end']
def label(t,z,b,disrupted,window=1):
    be=.1*(b/c['ab_res_4b_mean'])**(.5*c['dlnw_dlnab_4b'])
    return classify_evection_r4(t,z.real,z.imag,be,sc,c['t_in'],c['t_res'],disrupted_flag=disrupted,smooth_window_pts=window)
def summarize(i,step):
    fn=Path('direct')/f'{i:02d}_{step}.npz'
    row=dict(phase=i,model='M4',step=step,status='unrun',label='unrun',end=np.nan,lock=np.nan)
    if not fn.exists():return row
    u=np.load(fn,allow_pickle=False)
    t=u['t'];q=u['q'];status=str(u['status'])
    assert np.all(np.diff(t)>0)
    initial=np.load('models/starts.npy')[i]
    assert np.max(abs((initial-initial[0])-(q[0]-q[0,0])))<1.e-12
    row.update(status=status,last=t[-1],cost=float(u['cost']))
    if status not in ['finished','disrupted']:
        row['label']='indeterminate'
        return row
    if status=='finished':assert abs(T-t[-1])<.01 and len(t)==1501
    b,z,ap=rates(q);ev=status=='disrupted'
    thin=slice(None,None,3)
    primary=label(t[thin],z[thin],b[thin],ev)
    secondary=label(t,z,b,ev)
    smooth=label(t[thin],z[thin],b[thin],ev,5)
    early=np.abs(z)>=.9
    early|=(ap<=0)|(ap>5*c['a_p_res'])|(ap*(1-np.abs(z))<1.2*b)
    final=abs(z[-1]) if status=='finished' else np.nan
    d=np.linalg.norm(q[:,:2,:2]-q[:,2:3,:2],axis=2)
    row.update(label=primary['outcome'],dense_label=secondary['outcome'],smooth_label=smooth['outcome'],end=final,
               lock=primary['sustained_capture'],ever=primary['ever_captured'],peak=primary['e_max'],peak_dense=abs(z).max(),
               min_star=d.min(),span=primary['dtheta_unw_late_deg'],amp=primary['A_theta_late_deg'],
               early_guard=bool(np.any(early[:-1])),points=len(t),ab_finish=b[-1],e0_osc=abs(z[0]))
    return row
four=pd.DataFrame([summarize(i,125) for i in range(16)])
full=pd.concat([sm,four],ignore_index=True)
full=full.merge(ph,on='phase',validate='many_to_one')
full.to_csv('scored.csv',index=False)
pd.DataFrame([summarize(i,step) for i in [0,7,15] for step in [125,62.5,'IAS15'] if Path(f'direct/{i:02d}_{step}.npz').exists()]).to_csv('resolution.csv',index=False)
assert len(full)==48
rows=[]
for tag in ['M0','M2','M4']:
    r=full[full.model.eq(tag)].sort_values('phase').set_index('phase')
    unknown=r.label.isin(['indeterminate','unrun'])
    capture=r.label.eq('sustained_capture')
    n=capture.sum()
    w=wilson_ci(n,16)
    bd=four.set_index('phase')
    ok=~unknown&~bd.label.isin(['indeterminate','unrun'])
    y=bd.label.eq('sustained_capture')
    miss=(~capture)&y&ok;false=capture&(~y)&ok
    dif=(r.end-bd.end).dropna()
    assert len(r)==16
    discord=int(miss.sum()+false.sum())
    rows.append(dict(model=tag,lock=n,ever=r.ever.eq(True).sum(),temporary=r.label.eq('temporary_capture').sum(),
              passage=r.label.eq('passage').sum(),disruption=r.label.eq('disruption').sum(),
              unrun=r.label.eq('unrun').sum(),uncertain=r.label.eq('indeterminate').sum(),sustained_lo=n/16,sustained_hi=(n+unknown.sum())/16,
              wilson_lo=w[1] if unknown.sum()==0 else np.nan,wilson_hi=w[2] if unknown.sum()==0 else np.nan,
              mean_full=r.end.mean() if r.end.count()==16 else np.nan,mean_valid=r.end.mean(),end_N=r.end.count(),
              paired_end_N=len(dif),paired_bias=dif.mean(),paired_MAE=dif.abs().mean(),false_pos=','.join(map(str,r.index[false])),
              false_neg=','.join(map(str,r.index[miss])),discordant=discord,
              exact_p=binomtest(int(miss.sum()),discord).pvalue if discord else 1.))
summary=pd.DataFrame(rows)
summary.to_csv('summary.csv',index=False)
print(summary.to_string(index=False))
for r in sm.itertuples():
    o=np.load(f'models/{r.model}_{r.phase:02d}.npz')
    cl=label(o['t'],o['z'],o['ab'],np.isfinite(r.event))
    assert cl['outcome']==r.label
print('Max initialization residual',ph[['res_a','res_e']].max().max())
print('Endpoints sampled across guard, cadence and smoothing disagreements',
      four.early_guard.sum(),(four.label!=four.dense_label).sum(),(four.label!=four.smooth_label).sum())
print('Validated model trajectories and state origins.')
