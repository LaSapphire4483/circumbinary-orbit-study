"""Score both archives from Cartesian states, without importing either group's analysis."""
from pathlib import Path
import json,os
import numpy as np, pandas as pd
os.chdir(Path(__file__).resolve().parent)
D=Path('../neon/data'); C=Path('../codex'); S=Path('starts')
read=lambda f:pd.read_csv(f,float_precision='round_trip')
cal=json.loads((C/'inputs/v1_calibration.json').read_text())
T=cal['t_end']; H=T/1500; mu=4*np.pi**2
def same(a,b,tol=1e-7):
    np.testing.assert_allclose(a,b,rtol=0,atol=tol,equal_nan=True)
def first(t,d):
    i=np.flatnonzero((t>=6000)&(abs(d)>180))
    return t[i[0]] if len(i) else np.nan
def score(q,t):
    cm=.5*(q[:,0]+q[:,1])
    x,y,u,v=(q[:,3]-cm).T
    h=x*v-y*u
    r=np.hypot(x,y)
    a=1/(2/r-(u*u+v*v)/mu)
    w=(v*h/mu-x/r)+1j*(-u*h/mu-y/r)
    bad=np.flatnonzero(~(np.isfinite(q).all(axis=(1,2))&(a>0)&(a<5)&(abs(w)<.99)))
    n=int(bad[0]) if len(bad) else len(t)
    t=t[:n]
    X,Y,U,V=(q[:n,2]-cm[:n]).T
    R=np.hypot(X,Y)
    F=X*V-Y*U; g=mu*1.03
    ao=1/(2/R-(U*U+V*V)/g)
    es=(X*U+Y*V)/np.sqrt(g*ao)
    lo=np.arctan2(-F*U/g-Y/R,F*V/g-X/R)+np.arctan2(es,1-R/ao)-es
    z=w[:n]*np.exp(-1j*lo)
    theta=np.unwrap(np.angle(z*z))
    d=np.degrees(theta-np.median(theta[(t>=6000)&(t<=12000)]))
    assert np.all(np.isfinite(d))
    return t,d,abs(z)
def summarize(q,t):
    tv,d,e=score(q,t)
    loss=first(tv,d)
    med=np.median(np.lib.stride_tricks.sliding_window_view(d,3),axis=1)
    med=np.r_[d[:2].mean(),med,d[-2:].mean()]
    idx=int(np.searchsorted(tv,loss)) if np.isfinite(loss) else -1
    return dict(t_unlock_seg=loss,seg_unlock=idx,sign_unlock=int(np.sign(d[idx])) if idx>=0 else 0,
                t_valid_end=tv[-1],early_stop=len(tv)<len(t),e_end=e[-1],
                e_max_post1230=e[1230:].max(),t_unlock_med3=first(tv,med))
def splice(p,q):
    x=p['states'][:1231,:4]
    t=p['time'] if 'time'in p else p['t']
    assert np.array_equal(x[-1],q['states'][0])
    same(t[1230],q['time'][0])
    return np.vstack([x[:-1],q['states']]),np.r_[t[:1230],q['time']]
def confirm(s,r):
    for k,v in s.items():
        if hasattr(r,k):
            try: same(float(v),float(getattr(r,k)),1e-9)
            except AssertionError:
                print(r,k,v);raise
# Late p7 and S6 cross-check
coarse=np.load(S/'coarse.npz'); old=np.load(S/'coarse_off_12.npz')
allq,allt=splice(coarse,old)
print('S6 original',summarize(allq,allt))
res=[]
for filename in ['p1a_long_range','p1a_sensitivity']:
    for r in read(D/(filename+'.csv')).itertuples():
        with np.load(S/(r.archive+'.npz')) as p,np.load(D/'p1a_states'/f'{r.tag}.npz') as q:
            s=summarize(*splice(p,q));confirm(s,r)
            res.append(dict(tag=r.tag,archive=r.archive,group=r.group,arm=r.arm,**s))
            if r.tag=='s6ref_coarse_off_tol12':
                print('First saved planet position separation [AU]',np.linalg.norm(q['states'][1,3,:2]-old['states'][1,3,:2]))
f=pd.DataFrame(res);f.to_csv('p7_rescore.csv',index=False)
print('from edge 1230',f.groupby('arm').t_unlock_seg.agg(['size','count']))
b=read(S/'bridge_summary.csv')
b['tag']=['s6ref_%s_%s_tol%d'%(r.seed,r.arm,round(-np.log10(r.rtol))) for r in b.itertuples()]
bf=b[['tag','unlock']].merge(f[['tag','t_unlock_seg']],on='tag')
bf['same_edge']=np.isclose(bf.unlock,bf.t_unlock_seg,atol=1e-7,rtol=0,equal_nan=True)
bf.to_csv('p7_bridge.csv',index=False);print(bf.to_string(index=False))
# Apply Neon's sliding and fixed sampling conventions to Codex S6 local replays.
local=read(D/'p1a_local_dense.csv')
js=json.loads((D/'p1a_summary.json').read_text())['local_dense_1488']
rows=[]
for tag in ['tol12','tol13']:
    v=local[local.rtag==tag]
    j=js[tag]; t0=allt[:1488]; q0=allq[:1488]
    with np.load(D/'p1a_states'/f'local_off12_s1488_{tag}.npz') as z:
        assert not z['guard_hits'] and np.array_equal(z['states_boundary'][0],allq[1488])
        tt,dd,_=score(np.vstack([q0,z['states_boundary']]),np.r_[t0,z['t_boundary']])
        same(dd[-12:],v.dtheta_boundary_end_deg)
        times=z['t_dense'][z['eval_idxs']]
        extra={}
        for tp in ('can','phys'):
            tx,dx,ex=score(np.vstack([q0,z[tp+'_states_eval']]),np.r_[t0,times])
            extra[tp+'_sampled_loss']=first(tx,dx)
            extra[tp+'_end_deg']=dx[-1]
    with np.load(S/f'local_{tag[-2:]}.npz') as l:
        assert np.array_equal(l['states'][0],allq[1488])
        time=l['t'];t,d,e=score(np.vstack([q0,l['states']]),np.r_[t0,time])
    d=d[-len(time):];e=e[-len(time):]
    p=e*np.exp(.5j*np.deg2rad(d))
    win=np.hanning(1601)
    hann=np.convolve(p,win/win.sum(),'valid')
    ang=np.degrees(2*np.unwrap(np.angle(hann)))
    centres=time[800:-800]
    row=dict(tag=tag,neon_boundary=first(tt,dd),codex_boundary=first(time[::1600],d[::1600]),
             neon_fixed=first(v.t_mid.values,v.dtheta_hann_deg.values),
             codex_fixed=first(centres[::1600],ang[::1600]),neon_sliding=j['hann_t_cross'],
             codex_sliding=first(centres,ang),neon_peak=j['e_max'],codex_peak=e.max(),**extra)
    print('local',row)
    rows.append(row)
    for name in ('boundary','fixed','sliding'):same(row['neon_'+name],row['codex_'+name])
    if tag=='tol12':
        pd.DataFrame(dict(year=centres,hann_deg=ang,edge_deg=d[800:-800])).to_csv('p7_plot_data.csv',index=False)
pd.DataFrame(rows).to_csv('p7_windows.csv',index=False)
# Earlier Codex analytic two-body check, including the complex-step f,g map (see starts/clocks.py).
A=cal['a_p_res']; V=(mu/A)**.5
x=read(C/'inputs/v1_16phase_initial_states.csv').query('phase_idx==7')[['p_rel_x','p_rel_y','p_rel_vx','p_rel_vy']].values[0]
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
a=read(D/'p1b_whfast_250checkpoints_rt.csv')
b=read(S/'clock_detail_rt.csv')
for left,right in [('seg','segment'),('t_target','nominal'),('sim_t','recorded'),('n_est','rounded'),('steps_done','steps_done'),('L6','L6'),('L30','L30')]:
    assert np.array_equal(a[left],b[right])
assert np.array_equal(a.n_est,np.rint(a.sim_t/.000125))
delta=a.n_est-a.steps_done
assert np.array_equal(a.seg[delta!=0],np.arange(960,1501,6)) and set(delta)=={0,-1}
six=read(D/'p1b_six_checkpoints.csv')
reset=read(D/'p1b_reset_invariance.csv')
sel=a.seg.isin(six.seg)
for col in ['t_est','t_counted']:
    e=abs(a.L6-kep(a[col].to_numpy()))
    a['codex_'+col]=e
    print('clock',col,'six,all,largest discrepancy',max(e[sel]),max(e),max(abs(e-a['err_'+col])))
    same(e,a['err_'+col],1e-9)
    if col=='t_counted':same(e,abs(b.err_counted_time),1e-9)
print('IAS15, resets',six[six.run.str.contains('ias15')].err_t_target.max(),reset.rel_diff.max())
a.to_csv('clock_crosscheck.csv',index=False)
def past(ph,k):
    if k:return np.load(C/'inputs'/f'p{ph}_{k}.npz')
    z=np.load(C/'inputs'/f'{ph:02d}_125.npz');step=float(z['step'])
    return dict(states=z['q'][:,[0,1,3,2]],t=np.rint(np.arange(1501)*H/step)*step)
# All 220 Neon intervention histories.
f2=D/'p2_states'
def neon_pre(source):
    if source.startswith('codex_'):
        _,p,k=source.split('_')
        return past(int(p[1:]),int(k[:-1])*1000)
    return np.load(f2/f'pre1230_{source}.npz')
rows=[]
for kind,file in [('late','p2_late_all_runs'),('full','p2_fullrun_p0_p15')]:
    for r in read(D/(file+'.csv')).itertuples():
        source=getattr(r,'source',f'own_p{r.phase:02d}')
        key=f'{kind}_{source}_{r.arm}_{r.rtag}'
        with np.load(f2/(key+'.npz')) as z:
            if kind=='late':
                with neon_pre(source) as prior:q,t=splice(prior,z)
            else:q,t=z['states'],z['time']
            assert r.guard_hits==int(z['guard_hits'])
            s=summarize(q,t)
            confirm(s,r)
            rows.append(dict(kind=kind,source=source,phase=r.phase,arm=r.arm,tol=r.rtag,guard=r.guard_hits,**s))
n=pd.DataFrame(rows)
n.to_csv('neon_rescore.csv',index=False)
print('Neon scores, early, guard',len(n),n.groupby(['kind','arm'])[['early_stop','guard']].sum())
print('Reported removal loss cases',n[(n.arm=='w0')&n.t_unlock_seg.notna()].to_string(index=False))
# Score Codex from raw edges with this same convention, including shadow sentinels.
cod=read(C/'results/events.csv')
rows=[]
for f in sorted((C/'results').glob('p*.npz')):
    with np.load(f) as z:
        ph,k,m=[int(z[a])for a in ('phase','archive','n')]
        p=past(ph,k);w=3 if k else 1
        tm=np.r_[p['t'][:1230],z['edge']]
        for j,arm in enumerate(['direct','half','off','sham']):
            for i,member in enumerate(['ref','plus','minus'][:w]):
                b=p['states'][:1231,[0,1,2,3+i]]
                c=z['states'][:,[0,1,2,3+i+j*w]]
                assert np.array_equal(b[-1],c[0])
                s=summarize(np.concatenate([b[:-1],c]),tm)
                s0=cod[(cod.phase==ph)&(cod.archive==k)&(cod.n==m)&(cod.arm==arm)&(cod.member==member)].iloc[0]
                same(s0.raw,s['t_unlock_seg'])
                same(s0.final_e,s['e_end'])
                rows.append(dict(phase=ph,archive=k,n=m,member=member,arm=arm,**s))
c=pd.DataFrame(rows);c.to_csv('codex_rescore.csv',index=False)
print('Codex edges rescored',len(c))
# Regenerate censored contrasts on the earlier common valid endpoint.
def compare(x,y):
    cut=min(x.t_valid_end,y.t_valid_end)
    b=x.t_unlock_seg; z=y.t_unlock_seg
    B=b<=cut+1e-7; Z=z<=cut+1e-7
    if B and Z:typ,dt='observed',z-b
    elif B:typ,dt='lower',cut-b
    elif Z:typ,dt='upper',z-cut
    else:typ,dt='unknown',np.nan
    return dict(cut=cut,typ=typ,years=dt,strong=typ in ('observed','lower') and dt>1500,
                e_peak_diff=y.e_max_post1230-x.e_max_post1230,e_end_diff=y.e_end-x.e_end,
                stopped=x.early_stop or y.early_stop,guarded=bool(x.guard or y.guard) if 'guard' in x else False)
nq=read(D/'p2_late_paired_summary.csv').set_index(['source','arm'])
pairs=[]
for (kind,src,ph,tag),grp in n.groupby(['kind','source','phase','tol']):
    g=grp.set_index('arm')
    for arm in g.index.drop('base'):
        a=compare(g.loc['base'],g.loc[arm])
        if kind=='late':
            o=nq.loc[(src,arm)]
            same(a['years'],o['dt_'+tag[-2:]])
            assert bool(a['strong'])==(o['cat_'+tag[-2:]]=='strong_delay')
        pairs.append(dict(kind=kind,source=src,phase=ph,tol=tag,arm=arm,**a))
pp=pd.DataFrame(pairs)
pp.to_csv('neon_pairs.csv',index=False)
new=pp[(pp.kind=='late')&pp.source.str.startswith('own')&(pp.phase!=7)]
for arm,g in new.groupby('arm'):
    print(arm,'pair types',g.typ.value_counts().to_dict(),'positive detected',sum((g.years>0)&g.typ.isin(['lower','observed'])),
          'negative detected',sum((g.years<0)&g.typ.isin(['upper','observed'])),'strong',sum(g.strong),
          'guarded',sum(g.guarded),'stopped',sum(g.stopped))
    print('medians of reported values (includes bounds)',g.groupby('tol').years.median().to_dict())
cp0=read(C/'results/pairs.csv').query('member=="ref"').set_index(['phase','archive','n'])
pairs=[]
for (ph,k,m),grp in c[c.member=='ref'].groupby(['phase','archive','n']):
    g=grp.set_index('arm')
    for arm in g.index.drop('direct'):
        a=compare(g.loc['direct'],g.loc[arm])
        if arm=='off':
            o=cp0.loc[(ph,k,m)]
            same(a['years'],o.raw_delay)
            assert a['typ']==o.raw_kind and bool(a['strong'])==o.raw_strong
        pairs.append(dict(phase=ph,archive=k,n=m,arm=arm,**a))
cp=pd.DataFrame(pairs)
cp.to_csv('codex_pairs.csv',index=False)
for arm,g in cp.groupby('arm'):
    print(arm,'pair types',g.typ.value_counts().to_dict(),'strong',sum(g.strong),'negative',sum((g.years<0)&g.typ.isin(['upper','observed'])))
    print('median including bounds',g.years.median())
nn=new[new.arm=='w0']; cc=cp[cp.arm=='off']
for name,v in [('Neon',nn),('Codex',cc)]:
    print(name,'e diff, #positive, median',[(a,(v[a]>0).sum(),v[a].median()) for a in ('e_peak_diff','e_end_diff')])
def label(row):
    if row.typ=='unknown':return '?'
    return {'lower':'>','observed':'','upper':'<'}[row.typ]+f'{row.years:.1f}'
def listed(g):return ' / '.join(label(x) for x in g.itertuples())
out=[]
for ph,u in nn.groupby('phase'):
    v=cc[cc.phase==ph]
    out.append(dict(phase=ph,neon=listed(u),codex=listed(v),neon_strong=bool(u.strong.all()),codex_strong=bool(v.strong.all()),
                    both=bool(u.strong.all() and v.strong.all()),codex_specific=bool(cp0.loc[ph].specific.all())))
phase=pd.DataFrame(out)
phase.to_csv('phase_comparison.csv',index=False)
print(phase.to_string(index=False))
print('Strong phases, own histories',phase[['neon_strong','codex_strong','both','codex_specific']].sum().to_dict())
anchors=[]
for src,u in pp[(pp.arm=='w0')&pp.source.str.startswith('codex_')].groupby('source'):
    ph=u.phase.iloc[0];k=int(src.split('_')[-1][:-1])*1000
    v=cc[(cc.phase==ph)&(cc.archive==k)]
    anchors.append(dict(source=src,neon=listed(u),codex=listed(v)))
anc=pd.DataFrame(anchors);anc.to_csv('same_starts.csv',index=False);print(anc.to_string(index=False))
# Validate the new, unblinded replays. Only the stated reference and off tracers enter the analysis.
re=pd.concat([read(f+'.csv') for f in ('short','long','horizon')],ignore_index=True)
a=[]; paths=[]
for file in sorted(Path('replays').glob('*.npz')):
    with np.load(file) as z:
        ph,k,tag,m=int(z['ph']),int(z['start']),str(z['tag']),int(z['n'])
        if ph==7:orig=allq
        else:
            orig=np.load(f2/f'pre1230_own_p{ph:02d}.npz')['states']
            if tag!='start':
                tail=np.load(f2/f'late_own_p{ph:02d}_w0_tol{tag}.npz')['states']
                orig=np.concatenate([orig[:-1],tail])
        for j in ([0,2] if tag=='start' else [2]):
            arm='base' if j==0 else 'off'
            sel=re[(re.phase==ph)&(re.start==k)&(re.n==m)&(re.tag.astype(str)==tag)&(re.arm==arm)]
            assert len(sel)==1 and str(z['status'])=='ok' and z['failed'][3+j]==0
            assert np.isfinite(z['smooth'][:,j]).all() and z['peak'][:,j].max()<.45
            x=z['states'][:,[0,1,2,3+j]]
            assert np.array_equal(x[0],orig[k]) and np.isfinite(x).all()
            q=np.concatenate([orig[:k],x]);t=np.arange(len(q))*H
            s=summarize(q,t);same(s['t_unlock_seg'],sel.iloc[0].raw)
            assert not s['early_stop'] and s['sign_unlock']==sel.iloc[0].sign
            a.append(dict(file=file.name,arm=arm,unscored_half=int(z['failed'][4]),unscored_sham=int(z['failed'][6]),**s))
            if tag!='start' and (ph,tag) in [(1,'12'),(6,'13'),(7,'12')]:
                tx,dx,ex=score(q,t)
                to,do,eo=score(orig,np.arange(len(orig))*H)
                for i in range(k,len(tx)):
                    paths.append(dict(phase=ph,start=k,step=m,edge=i,time=tx[i],angle=dx[i],original=do[i],e=ex[i],original_e=eo[i],
                                       pos_gap=np.linalg.norm(q[i,3,:2]-orig[i,3,:2])))
a=pd.DataFrame(a)
a.to_csv('replay_checks.csv',index=False)
p=pd.DataFrame(paths);p.to_csv('event_paths.csv',index=False)
print('Validated replay arms, batches, batches with unscored failures',len(a),a.file.nunique(),a[(a.unscored_half!=0)|(a.unscored_sham!=0)].file.nunique())
assert len(n)==220 and len(c)==200 and len(re)==len(a)==30 and len(f:=read('p7_rescore.csv'))==26
print('All archived stage-7 edge-event checks passed. Timing failures in the post-exchange integrator comparison are retained.')
# Fresh scoring for the later spatial-order diagnostics and the matched controls.
def match_state(ph,start,n,L,kind):
    if kind=='orders':
        file=Path(kind)/f'L{L}_{n}.npz'
    else:
        file=Path(kind)/f'p{ph}_{start}_L{L}_{n}.npz'
    if ph==7:ref=allq
    else:
        ref=np.load(f2/f'pre1230_own_p{ph:02d}.npz')['states']
        if start!=1230:
            tag='12' if ph==1 else '13'
            r=np.load(f2/f'late_own_p{ph:02d}_w0_tol{tag}.npz')['states']
            ref=np.concatenate([ref[:-1],r])
    if not file.is_file():
        assert kind=='controls' and L==20
        tag='12' if start!=1230 else 'start'
        file=Path('replays')/f'p{ph:02d}_{tag}_{n}.npz'
    z=np.load(file);st=z['states']
    if st.shape[1]==7:st=st[:,[0,1,2,5]]
    assert np.array_equal(st[0],ref[start]) and not z['failed'][5] and str(z['status'])=='ok'
    mix=np.concatenate([ref[:start],st]);s=summarize(mix,H*np.arange(len(mix)))
    assert not s['early_stop']
    return s,st[:,:3]
for mode in ('orders','controls'):
    histories={}
    files=read(mode+'.csv')
    for r in files.itertuples():
        ph=getattr(r,'ph',6);st=getattr(r,'start',1451);key=(ph,st,r.n)
        s,bodies=match_state(ph,st,r.n,r.L,mode)
        same(s['t_unlock_seg'],r.raw)
        assert np.array_equal(histories.setdefault(key,bodies),bodies)
    print('verified',mode,len(files),'event labels and',len(histories),'matched massive histories')
print('Late phase evidence. References only, no calibration.')
for x0 in [n[(n.phase!=7)&n.source.str.startswith('own')&(n.kind=='late')],c[c.member=='ref']]:
    print(x0.groupby('arm')[['t_unlock_seg','t_unlock_med3']].count().to_string())
