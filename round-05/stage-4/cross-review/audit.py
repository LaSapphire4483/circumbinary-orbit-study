"""Post-exchange comparison. Reads only sealed archives. See README for execution."""
import os,hashlib,json
from pathlib import Path
import numpy as np, pandas as pd
neon=Path(os.environ['NEON'])
codex=Path(os.environ['CODEX'])
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def check(manifest,root):
    rows=manifest.read_text().strip().splitlines()
    for row in rows:
        h,p=row.split(maxsplit=1)
        assert sha(root/p)==h, p
    print(manifest.name,len(rows),sha(manifest))
    return len(rows)
for n in ('seal_prereg.txt','seal_final.txt'):
    check(neon/n,neon.parents[2])
check(codex/'MANIFEST.sha256',codex)
N=neon/'data'
Ts=N/'timeseries'
C=codex/'results'
T=float(json.loads((codex/'inputs/v1_calibration.json').read_text())['t_end'])
H=T/1500
print('T, H',T,H)
methods=['whfast_dt','whfast_dt2','ias15']
controls=['kepler_ias15','kepler_whfast_dt']
def rate(t,y,lo,hi,inside=False):
    # Original Neon uses the *right* timestamp for inclusion.
    start=(t[:-1]>=lo-1e-7) if inside else (t[1:]>lo+1e-9)
    use=start&(t[1:]<=hi+1e-9)
    return np.diff(y)[use].sum()/np.diff(t)[use].sum()
def with0(a):return np.r_[0.,a]
F=pd.concat([pd.read_csv(N/x) for x in ('s4_p7_ftle_summary.csv','s4_batch2b_conv_and_exploratory.csv')])
cols=['ftle_mid_6k_12k','ftle_onset_12k_19k','ftle_unlock_19k_end','ftle_full_0_end']
wins=[(6000,12000),(12000,19000),(19000,23246),(0,23246)]
checks=[]
for row in F.itertuples():
    z=np.load(Ts/f's4_varftle_p{row.phase_idx}_{row.tag}.npz')
    t=with0(z[row.probe_id+'_t']);y=with0(z[row.probe_id+'_cum_log'])
    assert np.allclose(np.diff(y)/np.diff(t),z[row.probe_id+'_ftle_step'],rtol=1e-8,atol=1e-11)
    rec=dict(phase=row.phase_idx,tag=row.tag,probe=row.probe_id)
    for col,(lo,hi) in zip(cols,wins):
        rec[col]=rate(t,y,lo,hi)
        assert abs(rec[col]-getattr(row,col))<1e-12
    checks.append(rec)
pd.DataFrame(checks).to_csv('reconstructed_rates.csv',index=False)
R=pd.DataFrame(checks).query('phase==7').groupby('tag')[cols].median()
print('reconstructed probes',len(checks))
print(R.to_string(float_format=lambda v:f'{v:.7f}'))
g=F[F.is_kepler][cols[1]].max()
print('A1 ratio vs maximum Kepler onset',R.loc[methods,cols[1]].to_numpy()/g)
def rel(a,b):return 2*abs(a-b)/(a+b)
for name in ['ias15','ias15_eps1e11']:
    m=R.loc[methods[:2]+[name],cols[-1]].to_numpy()
    print('A3',name,np.ptp(m)/np.mean(m),rel(m[1],m[2]))
# Compare the original finite-difference scale and interval separately.
fd=[]
for tag in methods+controls:
    z=np.load(Ts/f's4_ftle_p7_{tag}.npz')
    for key in z.files:
        if not key.endswith('_ftle_cum'):continue
        probe=key[:-len('_ftle_cum')]
        assert abs(z[probe+'_t'][-1]-T)<.001
        scale,interval,direction=probe.split('_')
        fd.append(dict(case=tag,scale=scale,interval=interval,direction=direction,full=z[key][-1]))
fd=pd.DataFrame(fd)
fd.to_csv('original_fd.csv',index=False)
fdmed=fd.groupby(['case','scale','interval']).full.median().unstack(['scale','interval'])
print('original FD medians across direction',fdmed.to_string())
print('A2 relative difference of scale medians by interval')
for tag in methods:
    print(tag,[rel(fdmed.loc[tag,('d1e-10',i)],fdmed.loc[tag,('d1e-12',i)]) for i in ['s6','s32']])
# Harmonized tangent protocol. Reset periods divide six segments. Use only common endpoints.
matched=[]; lines=[]
def collect(tag,t,y):
    assert len(t)==251 and np.max(abs(t-6*H*np.arange(251)))<.001
    for i,(a,b) in enumerate(zip(t,y)):
        lines.append(dict(case=tag,seg=6*i,t=a,log=b))
    for w,(lo,hi) in zip(['early','precursor','late','full'],wins):
        ii=np.flatnonzero((6*H*np.arange(251)>=lo)&(6*H*np.arange(251)<=hi))
        i,j=ii[0],ii[-1]
        matched.append(dict(case=tag,window=w,first=i*6,last=j*6,start=t[i],end=t[j],rate=(y[j]-y[i])/(t[j]-t[i])))
for tag in methods+controls+['ias15_eps1e11','ias15_shadow_plus1e10']:
    z=np.load(Ts/f's4_varftle_p7_{tag}.npz')
    collect(tag,with0(z['var_d1e0_s6_ex_t']),with0(z['var_d1e0_s6_ex_cum_log']))
for tag in ['coarse','fine','static','kepler']:
    z=np.load(C/f'tangent_{tag}.npz')
    collect('codex_'+tag,np.arange(251)*6*H,with0(z['logs'][:,0].cumsum())[::6])
L=pd.DataFrame(lines);L.to_csv('growth_curves.csv',index=False)
M=pd.DataFrame(matched); M.to_csv('matched_growth.csv',index=False)
print(M.head(4).to_string(index=False))
print(M.pivot(index='case',columns='window',values='rate').to_string(float_format=lambda v:f'{v:.8f}'))
# Projection: orthogonal norm is not complementary to parallel norm.
for tag in methods:
    z=np.load(Ts/f's4_varftle_p7_{tag}.npz')
    t=z['var_d1e0_s6_ex_t']; b=z['var_d1e0_s6_ex_frac_orth'][(t>12000)&(t<=19000)]
    print('orthogonal, parallel, mean squared orthogonal',tag,b.mean(),np.sqrt(1-b**2).mean(),(b**2).mean())
# Unreset pairs. Independent re-evaluation of each of the six sign/solver pairings.
def theta_event(z):
    th=np.unwrap(np.angle((z['X']+1j*z['Y'])**2)); t=z['t_yr']
    mid=np.median(th[(t>=6000)&(t<=12000)])
    return t[np.flatnonzero((t>6000)&(abs(th-mid)>np.pi))[0]]
def first(t,mask):
    j=np.flatnonzero(mask)
    return t[j[0]] if len(j) else np.nan
def radius(z):return z['px_rel']+1j*z['py_rel']
geom=pd.read_csv(N/'s4_p7_burst_geometry.csv')
s=pd.read_csv(N/'s4_p7_unrenorm_summary.csv')
u=[]
for tag in methods:
    z=np.load(Ts/f's4_p7_{tag}_ref.npz')
    for sg,name in [('+','plus1e10'),('-','minus1e10')]:
        v=np.load(Ts/f's4_p7_{tag}_{name}.npz')
        t=z['t_yr']; assert np.array_equal(t,v['t_yr'])
        j=int((sg=='-'))+4
        own=np.load(C/'coarse.npz')['states'][0]
        def getpos(k):
            return np.array([k['p'+f+'_inert'][0] for f in ('x','y','vx','vy')])
        assert np.allclose(getpos(z),own[3],atol=1e-14,rtol=0)
        assert np.allclose(getpos(v),own[j],atol=1e-14,rtol=0)
        cut=min(theta_event(z),theta_event(v))
        D=abs(radius(v)-radius(z)); td=first(t,D>=.1)
        a=geom[(geom.group=='4body_'+tag)&(np.sign(geom.pert)==(1 if sg=='+' else -1))]
        sh=s[(s.group=='4body_'+tag)&(np.sign(s.pert)==(1 if sg=='+' else -1))].iloc[0]
        assert abs(cut-sh.earlier_unlock_yr)<1e-6 and abs(td-sh.first_dr_0p10_yr)<1e-6
        assert len(a)==len(z['cp_seg_indices'])
        assert np.allclose(D[z['cp_seg_indices']],a.dr_inst_au,atol=1e-13)
        pre=a[a.t_yr<cut]; ok1=pre.de_vec_20yr>.005; ok2=(pre.dr_geom_20yr_au>.002)&(pre.dag_20yr_au>.0001)
        phase=first(a.t_yr.values,a.dlam_wrapped_rad>=.1)
        hybrid=first(a.t_yr.values,np.maximum(a.dlam_wrapped_rad,a.cum_abs_dlam_rad)>=.1)
        assert abs(hybrid-sh.t_phase_0p1rad_yr)<1e-6
        gm=first(a.t_yr.values,(a.de_vec_20yr>=.005)|(a.dr_geom_20yr_au>=.002))
        bin_diff=abs((v['s1_x']-v['s2_x']+1j*(v['s1_y']-v['s2_y']))-(z['s1_x']-z['s2_x']+1j*(z['s1_y']-z['s2_y'])))
        u.append(dict(case=tag,sign=sg,first_D=td,unlock=cut,D_lead=cut-td,phase_wrapped=phase,phase_hybrid=hybrid,lag_hybrid=gm-hybrid,first_geometry=gm,lag=gm-phase,B1=ok1.any(),B2=ok2.any(),B1_5yr=(pre.de_vec_5yr>.005).any(),max_pre_dr=pre.dr_geom_20yr_au.max(),max_pre_de=pre.de_vec_20yr.max(),max_pre_dag=pre.dag_20yr_au.max(),n_check=len(a),max_binary_vector_diff_au=bin_diff.max()))
u=pd.DataFrame(u)
print(u.to_string(index=False,float_format=lambda v:f'{v:.6g}'))
u.to_csv('neon_pairing.csv',index=False)
# Re-measure the archived filtered, downsampled angles.
angles=np.load(N/'s4_p7_ias15_d2_angles.npz')
t=angles['t_yr'];theta=angles['theta_deg'];psi=angles['psi_deg']
mid=np.median(theta[(t>=19000)&(t<=20000)])
tc=first(t,(t>=19500)&(abs(theta-mid)>180))
print('archived angle cadence / samples / theta',np.median(np.diff(t)),len(t),tc)
angles_out=[]
for W in [50,100]:
    ix=np.arange(0,len(t)-W*10,100)
    turn=psi[ix+W*10]<psi[ix]
    tpsi=next(t[ix[i]] for i in range(len(turn)-9) if t[ix[i]]>=19500 and turn[i:i+10].all())
    print('window, psi, lag',W,tpsi,tc-tpsi)
    angles_out.append(dict(window=W,psi=tpsi,theta=tc,lag=tc-tpsi))
bins=np.arange(5000,len(t)-1000,1000)
pbin=first(t[bins],psi[bins+1000]<psi[bins]); tbin=first(t[bins],[max(abs(theta[i:i+1001]-mid))>180 for i in bins])
print('100-yr bins',pbin,tbin,tbin-pbin)
angles_out.append(dict(window='100_bin',psi=pbin,theta=tbin,lag=tbin-pbin))
pd.DataFrame(angles_out).to_csv('angles.csv',index=False)
# Descriptive sensitivity only. A fitted slope is not a Lyapunov exponent.
slopes=[]
for (tag,sg),a in geom[geom.group.str.startswith('4body')].groupby(['group','pert']):
    # Closest available checkpoints to the two nominal edges.
    t=a.t_yr.to_numpy()
    lo=t[np.argmin(abs(t-12000))]; hi=t[np.argmin(abs(t-19000))]
    for phase_col in ['dlam_wrapped_rad','hybrid']:
        x=a.dlam_wrapped_rad if phase_col!='hybrid' else np.maximum(a.dlam_wrapped_rad,a.cum_abs_dlam_rad)
        for geom_col in ['de_vec_20yr','dr_geom_20yr_au']:
            y=a[geom_col]
            mask=(t>=lo)&(t<=hi)&x.between(1e-10,.01)&y.between(1e-10,.01)
            xx=t[mask]
            if len(xx)<3: continue
            def fit(z):
                val=np.log(z[mask].to_numpy())
                return np.polyfit(xx,val,1)[0],np.corrcoef(xx,val)[0,1]**2
            px,rx=fit(x);py,ry=fit(y)
            slopes.append(dict(case=tag,sign='+' if sg>0 else '-',phase_col=phase_col,geom_col=geom_col,n=len(xx),first=xx[0],last=xx[-1],slope_phase=px,R2_phase=rx,slope_geom=py,R2_geom=ry))
ss=pd.DataFrame(slopes);ss.to_csv('slope_sensitivity.csv',index=False)
print(ss[ss.geom_col=='de_vec_20yr'].to_string(index=False,float_format=lambda v:f'{v:.4g}'))
