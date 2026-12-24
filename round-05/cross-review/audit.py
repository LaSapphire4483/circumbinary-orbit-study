"""After-exchange checks. No new validation point used."""
from replay import *
from replay import x as e2_axis
from hashlib import sha256
from scipy.stats import binomtest
from scipy.interpolate import RegularGridInterpolator
import hashlib
out=Path("outputs")
for line in (D.parent/'preregistration_sha256.txt').read_text().splitlines():
    h,fn=line.split()
    assert hashlib.sha256((Path('inputs')/fn).read_bytes()).hexdigest()==h
print('PASS all six registered inputs')
man=pd.read_csv(D/'r4_16phase_manifest.csv')
man['tag']=man.system_label.str[:2]
m=man.merge(pd.read_csv(C/'archived_pairs.csv'),left_on=['tag','phase_idx'],right_on=['tag','i'],validate='1:1')
assert len(m)==48 and all(m.Nbody==m.r4_4body_outcome) and all(m.emp==m.r4_emp1d_outcome)
delta=np.abs(m[['theta','lambda_out','lambda_b','M_p']].to_numpy()-m[['theta0_deg','lambda_out0_deg','lambda_b0_deg','M_p0_deg']].to_numpy())
print('PASS 48 matching phase sets and fourth-round labels. Max absolute difference in degrees',delta.max())
disc=pd.read_csv(D/'stageB_discriminating_16phase.csv')
assert len(disc)==240
sums=[]
for (ao,model),q in disc.groupby(['a_out','model']):
    q=q.sort_values('phase_idx')
    summary=pd.read_csv(D/'stageB_discriminating_summary.csv').query('a_out==@ao and model==@model').iloc[0]
    assert q.phase_idx.tolist()==list(range(16)) and summary.n_sust==q.sustained_capture.sum() and summary.n_temp==q.temporary_capture.sum()
    assert np.isclose(q.e_final.mean(),summary.e_final_mean)
    base=disc[(disc.a_out==ao)&(disc.model.str.startswith('M4'))].sort_values('phase_idx')
    dif=q.e_final.to_numpy()-base.e_final.to_numpy()
    x=q.sustained_capture.to_numpy();y=base.sustained_capture.to_numpy()
    n1=sum(x&~y);n2=sum(y&~x);p=binomtest(n1,n1+n2).pvalue if n1+n2 else 1.
    assert np.isnan(summary.mcnemar_vs_4b_p) or np.isclose(summary.mcnemar_vs_4b_p,p)
    sums.append(dict(a_out=ao,model=model,sustained=sum(x),temporary=sum(q.temporary_capture),passage=sum(q.outcome=='passage'),mean=q.e_final.mean(),bias=dif.mean(),MAE=np.abs(dif).mean(),RMSE=np.sqrt(np.mean(dif**2)),miss=','.join(map(str,q[~x&y].phase_idx)),p=p))
pd.DataFrame(sums).to_csv(out/'by_model.csv',index=False)
print('PASS 240 model rows incl. M4 archive, paired p-values, 15 summary rows')
piv=R.pivot(index='phase_idx',columns='model',values='e_final')
piv.columns=piv.columns.str[:2]
for model in ['M0','M1','M2','M3','M4']:
    piv['label_'+model]=R[R.model.str.startswith(model)].set_index('phase_idx').outcome
piv['M2_abs_error']=abs(piv.M2-piv.M4)
piv['M3_abs_error']=abs(piv.M3-piv.M4)
piv.to_csv(out/'phase_table.csv')
def rg(x,y,r):
    k=max(25,len(x)//12)
    w=5 if len(x)==501 else 15
    amp=abs(np.convolve(x+1j*y,np.ones(w)/w,mode='same'))
    def ag(sl): return r[sl].mean()/(1+.5*amp[sl].mean()**2)
    return 100*(ag(slice(-k,None))/ag(slice(None,k))-1)
pilots=[]
pa=pd.read_csv(D/'stageA_pilot_convergence.csv')
for r in pa.itertuples():
    z=np.load(D/'timeseries'/f'pilot_{r.system_label}_p{r.phase_idx}_{r.variant}.npz',allow_pickle=False)
    x,y,rad=z['X'],z['Y'],z['r_p']
    assert np.max(abs(z['e']-np.hypot(x,y)))<1e-10 and abs(z['e'][-1]-r.e_final)<1e-10
    assert abs(rg(x,y,rad)-r.delta_ag_pct)<1.e-8
    th=np.unwrap(np.angle((x+1j*y)**2)[-r.n_out//5:])
    span=np.degrees(np.ptp(th));d=np.diff(th)
    lock=bool(span<320 and np.any(d[1:]*d[:-1]<0))
    assert lock==r.sustained_capture and r.outcome_raw==r.outcome_mean_sm
    ref=pa[(pa.system_label==r.system_label)&(pa.phase_idx==r.phase_idx)&(pa.variant=='r4_exact')].iloc[0]
    pilots.append(dict(outer=r.a_out,phase=r.phase_idx,variant=r.variant,span=span,lock=lock,efin=r.e_final,delta_percent=100*(r.e_final/ref.e_final-1),rg_percent=r.delta_ag_pct,rg_downsample4_pct=rg(x[::4],y[::4],rad[::4]) if r.n_out==2000 else None))
pilots=pd.DataFrame(pilots)
pilots.to_csv(out/'pilots.csv',index=False)
print('PASS 20 pilot time series. I2 IAS15 full vs subsampled radius proxy')
print(pilots.query('outer==4.3 and variant=="ias15_eps1e9"').to_string(index=False))
for r in R[R.phase_idx.isin([0,7,15])&(~R.model.str.startswith('M4'))].itertuples():
    z=np.load(D/'timeseries'/f'disc_{lab}_{r.model}_p{r.phase_idx}.npz',allow_pickle=False)
    assert np.max(abs(z['e']-np.hypot(z['X'],z['Y'])))<1.e-10 and abs(z['e'][-1]-r.e_final)<1e-10
print('PASS 12 ODE time series')
checks=pd.read_csv('outputs/replay.csv')
for name in ['M2','M3']:
    for steps in (10000,20000,40000):
        v=checks.query('steps==@steps and model==@name').sort_values('phase')
        rr=R[R.model.str.startswith(name)].sort_values('phase_idx')
        assert np.array_equal(v.late_lock,rr.sustained_capture)
        assert max(abs(v.efin.to_numpy()-rr.e_final.to_numpy()))<(1.e-7 if steps==40000 else 2.e-6)
    print('PASS',name,'three resolutions and all 16 phases')
cp=pd.read_csv('followup/data/cross.csv')
ng=cp.query('seed=="Neon" and fit=="as_is" and ias==True')
print('Neon ICs with independent IAS15, maximum angular rate difference',abs(ng.g-ng.g_Neon).max())
st=pd.read_csv('followup/data/states.csv')
assert st.same_tol.all()
print('max difference to Neon using reconstructed repository code',max(abs(ng.g_Neon.to_numpy()-st[st.seed.eq('Neon')&st.fit.eq('as_is')].neon_replay.to_numpy())))
sg=pd.read_csv('followup/data/same_grid.csv')
q=sg[~sg.ias];print('WH grid matching to 0.07 W',sum(q.residual_W.abs()<.07),'of',len(q))
print('0.225 difference from two starts',ng.iloc[-1].g-sg.query('b==.099606 and e_target==.225 and ias==True').iloc[0].g)
Wobs=pd.read_csv(C/'bounds.csv').query('tag=="I2"').iloc[0].W
assert abs(Wobs-W)<1e-12
# Cross-evaluate Neon's 2D lookup at old Codex short detached states.
sh=pd.read_csv(C/'shadows.csv')
sh=sh[sh.key.str.startswith('I2')&(~sh.ias)].copy()
sh['M2_lookup']=RegularGridInterpolator((b,e2_axis),G)(np.column_stack([sh.ab,sh.e_free**2]))
sh['M2_error_W']=(sh.M2_lookup-sh.rate)/W
sh['M0_error_W']=(sh.scaled_same_clipped-sh.rate)/W
sh.to_csv(out/'detached.csv',index=False)
for region in [sh[sh.frac>=.9],sh[(sh.frac>=.9)&(sh.e_free<=.2)]]:
    print('N, M0/M2 absolute median in W',len(region),region.M0_error_W.abs().median(),region.M2_error_W.abs().median())
print(sh[(sh.key=='I2_07_250')&(sh.frac==.75)][['rate','e_free','M2_lookup','M0_error_W','M2_error_W']].to_string(index=False))
