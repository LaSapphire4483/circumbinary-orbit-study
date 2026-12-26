"""Post-exchange R05/S5 cross-check. Use only NumPy, pandas, the standard library and cc."""
import hashlib,io,itertools,json,os,subprocess,tempfile
from pathlib import Path
import numpy as np
import pandas as pd

here=Path(__file__).resolve().parent
os.chdir(here)
N=here.parent/'neon'; D=N/'data'; Z=D/'timeseries'
C=here.parent/'codex'; R=C/'results'
S4=Path(os.environ.get('S4',here.parents[1]/'stage-4')).resolve()
Z4=S4/'neon/data/timeseries'
def csv(p):return pd.read_csv(p,float_precision='round_trip')
def save(a,name):
    d=pd.DataFrame(a);d.to_csv(name+'.csv',index=False)
    return d
def seal(file,root):
    rows=file.read_text().splitlines()
    for line in rows:
        digest,name=line.split(maxsplit=1)
        assert hashlib.sha256((root/name).read_bytes()).hexdigest()==digest,name
    print(file.name,len(rows),'OK')
for file in ['seal_prereg.txt','seal_final.txt']:seal(N/file,N.parents[2])
seal(C/'MANIFEST.sha256',C)
meta=json.loads((D/'s5_part2_meta.json').read_text())
c=json.loads((C/'inputs/v1_calibration.json').read_text())
T=c['t_end']; H=T/1500; mu=4*np.pi**2; A=c['a_p_res']; V=(mu/A)**.5
x=np.load(R/'kepler.npz')['states'][0,3]
seg=np.arange(6,1501,6)
check=np.isin(seg,[390,774,780,1224,1230,1500])
windows={'early':(390,774),'precursor':(780,1224),'late':(1230,1500),'full':(0,1500)}
def norm(v):return np.sqrt((v*v).sum(axis=-1))
def kep(t,h=1e-20):
    # Codex independent eccentric-anomaly f,g map with complex-step derivatives
    q=x+np.array([1j*h*A,0,0,0])
    r,u=q[:2],q[2:]; r0=norm(r); a=1/(2/r0-u@u/mu)
    nu=np.sqrt(mu/a**3); b=r@u/np.sqrt(mu*a); E=nu*t
    for _ in range(10):
        E-=(E-(1-r0/a)*np.sin(E)+b*(1-np.cos(E))-nu*t)/(1-(1-r0/a)*np.cos(E)+b*np.sin(E))
    f=1-a/r0*(1-np.cos(E));g=(r0/a*np.sin(E)+b*(1-np.cos(E)))/nu
    y=f[:,None]*r+g[:,None]*u
    fd=-np.sqrt(mu*a)*np.sin(E)/r0/norm(y);gd=1-a/norm(y)*(1-np.cos(E))
    w=np.column_stack((y,fd[:,None]*r+gd[:,None]*u))
    return np.log(norm(w.imag/h/[A,A,V,V]))
def neon(tag):return np.load(Z/f's5_var_p7_{tag}.npz')
f=neon('kepler_whfast_dt'); t=f['s6_t']; L=f['s6_cum_log']
with tempfile.TemporaryDirectory() as tmp:
    exe=str(Path(tmp)/'clock')
    subprocess.run(['cc','-O2','-fno-fast-math','clock.c','-o',exe],check=True)
    def step(k):
        buf=subprocess.check_output([exe,str(T),str(k)])
        return np.loadtxt(io.BytesIO(buf),delimiter=',')
    c1=step(1);c2=step(2)
assert np.array_equal(t,c2[:,2]) and not np.array_equal(t,c1[:,2])
obs=c2[:,3]
assert np.max(abs(kep(obs)-kep(obs,1e-26)))<1e-9
fk=neon('kepler_ias15')
clock=save(dict(segment=seg,checkpoint=check,nominal=seg*H,archived=t,one_add_clock=c1[:,2],
                steps=c2[:,1].astype(int),step_time=obs,whfast_log=L,err_nominal=L-kep(seg*H),
                err_archived=L-kep(t),err_step_time=L-kep(obs),err_ias=fk['s6_cum_log']-kep(fk['s6_t'])),'clock')
print('max abs stretch errors, six endpoints (True) / other 244 (False)')
print(clock.filter(like='err').abs().groupby(check).max().to_string())
print('max abs time offsets (yr), reported-nominal, step-reported, step-nominal',
      max(abs(t-seg*H)),max(abs(obs-t)),max(abs(obs-seg*H)))
assert abs(max(abs(clock.err_nominal[check]))-meta['kepler_control_errors']['kepler_whfast_dt']['max_cum_log_err'])<1e-9
runs=[];resets=[]
n_csv=csv(D/'s5_part2_p7_crossed_var.csv')
def rate(t,l,i,j):
    return (l[j]-l[i])/(t[j]-t[i])
def put(team,tag,phase,kind,solver,dx,t,l,k):
    rec=dict(team=team,case=tag,phase=phase,kind=kind,solver=solver,dx=dx)
    for name,(i,j) in windows.items():
        a,b=i//k,j//k
        rec[name]=rate(t,l,a,b)
        rec[name+'_yr']=t[b]-t[a]
        rec[name+'_ln']=l[b]-l[a]
    runs.append(rec)
    return rec
put('analytic','Kepler',7,'regular','analytic',0,np.arange(1501)*H,kep(np.arange(1501)*H),1)
for row in n_csv.query('reset_segs==6').itertuples():
    f=neon(row.tag); t=np.r_[0,f['s6_t']];l=np.r_[0,f['s6_cum_log']]
    assert len(l)==251 and (np.diff(t)>0).all()
    rec=put('Neon',row.tag,7,'regular' if row.is_kepler or row.is_static else 'moving',
            row.solver_group,int(round(row.dx_pert_au*1e10)),t,l,6)
    for name,(i,j) in windows.items():
        assert abs(rec[name]-getattr(row,f'rate_{i}_{j}'))<2e-14
    if 's30_t' in f:
        t30=np.r_[0,f['s30_t']];l30=np.r_[0,f['s30_cum_log']]
        assert np.array_equal(t[::5],t30)
        row30=n_csv[(n_csv.tag==row.tag)&(n_csv.reset_segs==30)].iloc[0]
        pre=rec['precursor'];pre30=row30.rate_780_1224
        how='crossed CSV only'
        if row.tag in ['ias15_eps9_dx0','ias15_eps11_dx0','static_ias15_dx0']:
            how='linear interpolation'
            vals=np.arange(51)*30
            est=(np.interp(1224,vals,l30)-l30[26])/(np.interp(1224,vals,t30)-t30[26])
            assert abs(est-pre30)<1e-15
        out=dict(case=row.tag,pre6=pre,pre30_csv=pre30,origin_1224=how,rel_csv=abs(pre30/pre-1),
                 included_in_gate=row.tag!='kepler_whfast_dt')
        for n,i,j in [('alternative',780,1230),('late',1230,1500),('full',0,1500)]:
            out['rel_'+n]=abs(rate(t30,l30,i//30,j//30)/rate(t,l,i//6,j//6)-1)
        resets.append(out)
rs=save(resets,'resets')
print(rs[['case','rel_csv','rel_alternative','rel_late','rel_full']].to_string(index=False))
for tag in ['kepler','static','coarse','fine','p0_32000','p0_64000','p15_32000','p15_64000']:
    f=np.load(R/(tag+'.npz'));t=f['t']; l=np.r_[0,f['logs'][:,0].cumsum()]
    assert f['lag'][0]==1 and np.isfinite(l).all()
    put('Codex',tag,int(f['phase']),'regular' if tag in ['kepler','static'] else 'moving',
        'split_'+str(int(f['n'])),0,t,l,1)
rates=save(runs,'growth')
for label in ['Neon','Codex']:
    obs=rates.query("team==@label and kind=='moving' and phase==7")
    regs=rates[(rates.team=='analytic')|((rates.team==label)&rates['case'].str.startswith('static'))]
    print(label,'p7',len(obs))
    for w in windows:
        base=regs[w].max()
        print(w,obs[w].min(),obs[w].max(),'min/base',obs[w].min()/base)
    assert obs.precursor.min()/regs.precursor.max()>10 and obs.late.min()/regs.late.max()>100

# Paired differences, descriptive two-way sums of squares without replication.
def describe(m):
    r,s=m.shape
    v0=m.mean()
    a=m.mean(1,keepdims=True)-v0; b=m.mean(0,keepdims=True)-v0
    e=m-v0-a-b
    ss=np.sum((m-v0)**2)
    u=np.sqrt(m.var(axis=0,ddof=1).mean())
    v=np.sqrt(m.var(axis=1,ddof=1).mean())
    return dict(sigma_start=u,sigma_method=v,ratio=u/v,start=s*np.sum(a*a)/ss,
                method=r*np.sum(b*b)/ss,interaction=np.sum(e*e)/ss)
def pairs(v):
    return np.array([abs(x-y) for x,y in itertools.combinations(v,2)])
def dist(v,label):
    return {label+'_'+n:y for n,y in zip(['min','median','max'],[v.min(),np.median(v),v.max()])}
mth=['whfast_dt','whfast_dt2','ias15_eps9']
aa=rates.query("team=='Neon' and kind=='moving'")
stats=[];sens=[]
for w in windows:
    piv=aa.pivot(index='dx',columns='solver',values=w)
    m=piv[mth].to_numpy()
    assert m.shape==(4,3) and np.isfinite(m).all()
    pooled=np.concatenate([pairs(col) for col in m.T])
    md=np.concatenate([pairs(row) for row in m])
    anchor=abs(piv['ias15_eps11']-piv['ias15_eps9']).dropna()
    row=dict(window=w,**describe(m),**dist(pooled,'within_start_change'),
        **dist(md,'within_method_change'),**dist(pairs(m[:,2]),'ias9_start_change'),
        tolerance0=anchor.loc[0],tolerance1=anchor.loc[1])
    assert abs(row['start']+row['method']+row['interaction']-1)<1e-13
    stats.append(row)
    for axis,labels in [(0,piv.index),(1,mth)]:
        for j,who in enumerate(labels):
            sens.append(dict(window=w,omitted_axis=['dx','solver'][axis],omitted=who,
                             **describe(np.delete(m,j,axis=axis))))
st=save(stats,'variance');sn=save(sens,'sensitivity')
print(st[['window','ratio','start','method','interaction','tolerance0','tolerance1','ias9_start_change_max','within_start_change_max']].to_string(index=False))
print(sn.groupby(['window','omitted_axis']).ratio.agg(['min','max']).to_string())
hist=[];meds={}
for old,new in zip(['whfast_dt','whfast_dt2','ias15','ias15_eps1e11','ias15_shadow_plus1e10'],
                  ['whfast_dt_dx0','whfast_dt2_dx0','ias15_eps9_dx0','ias15_eps11_dx0','ias15_eps9_dxp1']):
    z=np.load(Z4/f's4_varftle_p7_{old}.npz')
    meds[old]=np.median([z[k][-1] for k in z.files if k.endswith('_ftle_cum')])
    t=np.r_[0,z['var_d1e0_s6_ex_t']];l=np.r_[0,z['var_d1e0_s6_ex_cum_log']]
    for w,(i,j) in windows.items():
        oldrate=rate(t,l,i//6,j//6)
        newrate=aa.loc[aa.case==new,w].item()
        hist.append(dict(s4=old,s5=new,window=w,old=oldrate,new=newrate,change=newrate/oldrate-1))
h=save(hist,'across_stages')
print(h.query("window=='late'").to_string(index=False))
for key in ['ias15','ias15_eps1e11']:
    vals=np.array([meds[k] for k in ['whfast_dt','whfast_dt2',key]])
    print('S4 A3',key,np.ptp(vals)/vals.mean(),np.ptp(vals[1:])/vals[1:].mean())
print('same direction, same x, all six implementations')
b=rates.query("phase==7 and kind=='moving' and dx==0")
print(b[['case','precursor','late','full']].to_string(index=False))
print('range/mean',[(w,np.ptp(b[w].values)/b[w].mean()) for w in windows])
fd=[]
for tag in ['kepler','static','coarse','fine']:
    z=np.load(R/(tag+'.npz'));u=np.nansum(z['logs'],axis=0)/T
    for j in range(2,6):
        fd.append(dict(case=tag,interval=z['lag'][j],eps=z['eps'][j],tangent=u[0],
                       stable=u[j],ordinary=u[j+8],gain_ordinary=u[j+8]/u[0]))
fd=save(fd,'offset_comparison')
print('Kepler ordinary / tangent',fd.query("case=='kepler'").gain_ordinary.tolist())

# Free shadows: rederive the unlock marker and build the original indicators
# from archived radial profiles, keeping frame and trigger definitions separate.
def getfree(tag,key):
    p=Z/f's5_unrenorm_p7_{tag}_{key}'
    z=dict(np.load(p.with_suffix('.npz')))
    meta=json.loads(p.with_name(p.name+'_meta.json').read_text())
    if tag!='static_ias15':
        old=dict(np.load(Z4/f's4_p7_{tag}_{key}.npz'))
        for k in set(z)&set(old)-{'units_json'}:
            assert np.array_equal(old[k],z[k],equal_nan=True),k
    t=z['t_yr']
    theta=np.unwrap(np.angle((z['X']+1j*z['Y'])**2))
    center=np.median(theta[(t>=6000)&(t<=12000)])
    cut=t[(t>6000)&(abs(theta-center)>np.pi)][0]
    assert np.isclose(cut,meta['t_unlock_yr'],rtol=0,atol=1e-8)
    return z,meta,cut
def first(t,cond):
    i=np.flatnonzero(cond)
    return t[i[0]] if len(i) else np.nan
events=[];copies=[]
for tag in ['whfast_dt','ias15','static_ias15']:
    ref,m0,c0=getfree(tag,'ref')
    t=ref['t_yr']
    for sg,suffix in [(1,'plus1e10'),(-1,'minus1e10')]:
        sh,m1,c1=getfree(tag,suffix); cut=min(c0,c1)
        assert np.array_equal(t,sh['t_yr'])
        D0=np.hypot(ref['px_rel']-sh['px_rel'],ref['py_rel']-sh['py_rel'])
        rows=[]
        for flag in ['kicked','nokick']:
            b0=m0['bursts_'+flag];b1=m1['bursts_'+flag]
            assert set(b0)==set(b1)
            for key in sorted(b0,key=int):
                a,b=b0[key],b1[key];i=int(key)
                def rms(k):
                    return np.mean((np.array(a[k])-np.array(b[k]))**2)**.5
                def de(k):
                    return np.hypot(a[k]['ex']-b[k]['ex'],a[k]['ey']-b[k]['ey'])
                r=dict(solver=tag,sign=sg,kicks=flag=='kicked',segment=i,t=t[i],cut=cut,
                       pre=(tag=='static_ias15' or t[i]+20<cut),de=de('avg20'),de5=de('avg5'),
                       dag=abs(a['avg20']['a_g']-b['avg20']['a_g']),
                       dr=rms('r_prof_inert_20'),G_pct=100*rms('r_prof_rot_20')/A)
                copies.append(r)
                if flag=='kicked':rows.append(r)
        q=pd.DataFrame(rows);p=q[q.pre]
        assert np.isfinite(q.G_pct).all()
        events.append(dict(solver=tag,sign=sg,position=first(t,D0>=.1),G_first=first(q.t.values,q.G_pct>=1),
                           unlock=(cut if tag!='static_ias15' else np.nan),
                           n_pre_1pct=sum(p.G_pct>=1),pre_max=p.G_pct.max(),all_max=q.G_pct.max(),
                           B1=(p.de>.005).any(),B2=((p.dr>.002)&(p.dag>.0001)).any()))
e=save(events,'events');b=save(copies,'profiles')
print('free shadows');print(e.to_string(index=False))
neon_raw=csv(D/'s5_part2_p7_dualframe_bursts.csv')
for row in neon_raw.itertuples():
    tag=row.group.removeprefix('4body_')
    x=b[(b.solver==tag)&(b.sign==np.sign(row.pert))&(abs(b.t-row.t_yr)<1e-6)&b.kicks]
    assert len(x)==1 and abs(x.G_pct.item()-row.G_rot_pct)<1e-10
    assert abs(x.de.item()-row.de_vec_20yr)<1e-12
old=csv(R/'burst.csv')
# Compare the actual common epochs set by the two separate protocols.
b['case']=b.solver
old['segment']=(old.t/H).round().astype(int)
keys=['case','sign','segment','kicks']
match=old[old.n==64000].merge(b,on=keys,suffixes=('_codex','_neon'),validate='1:1')
assert np.max(abs(match.t_codex-match.t_neon))<1e-8
for k in ['de','dag','dr']:
    match[k+'_absdiff']=abs(match[k+'_codex']-match[k+'_neon'])
save(match,'matched_copies')
print('matched copies',len(match),match.filter(like='absdiff').max().to_dict())
print('complete 20 yr windows, original Codex',old[old.complete_before].groupby(['case','sign','n','kicks'])[['B1','B2']].any().groupby(['n','kicks']).sum())
pairs20=[]
for (tag,sg),q in match[abs(match.t_neon-20998)<1].groupby(['case','sign']):
    assert len(q)==2
    def rel(k):
        return abs(q.loc[~q.kicks,k].item()/q.loc[q.kicks,k].item()-1)*100
    pairs20.append(dict(case=tag,sign=sg,
        **{k:rel(k) for k in ['de_neon','de_codex','dr_neon','dr_codex','G_pct']}))
print(save(pairs20,'kick_effect_percent').to_string(index=False))
ex=[]
for f in sorted(R.glob('p*_*.csv')):
    if not f.stem.startswith(('p0_','p15_')):continue
    for (sg,wind),g in csv(f).groupby(['sign','window']):
        groups=g.groupby(g.segment//5).median(numeric_only=True)
        def threshold(v,lim):
            y=np.array(v)>lim
            return first(groups.year.values,y[:-2]&y[1:-1]&y[2:])
        d0=threshold(groups.D,.1);g0=threshold(groups.G,.01)
        ex.append(dict(case=f.stem,sign=sg,window=wind,position=d0,geometry=g0,lag=g0-d0))
ext=save(ex,'extensions')
assert len(ext)==16 and ext.lag.min()>0 and ext.groupby(['case','sign']).lag.nunique().max()==1
print('Codex additional phases',ext.groupby(ext.case.str.split('_').str[0]).lag.agg(['min','max']))
