"""Offline post-seal cross-reading. No integration and no writes to either sealed study."""
from pathlib import Path
import os,sys,shutil,tempfile,ast,csv,hashlib
import numpy as np,pandas as pd
A=Path(__file__).resolve().parent
S=A.parent; C=S/'codex'; N=S/'neon'/'data'; OLD11=S.parent/'stage-11'
sys.dont_write_bytecode=True
os.environ['EP12']=str(S/'shared')
work=tempfile.TemporaryDirectory()
os.chdir(work.name)
for name in ['src','inputs']:shutil.copytree(C/name,name)
sys.path.insert(0,str(C))
from analyze import H,past,clock,vcorr,build,loadlib,bg,hashes,score
build('flow')
lib=loadlib('flow')
grid=[96000,128000]
edge=np.arange(1300,1501)
states={}; paths={}; results={}; equality=[]; checks=[]
def same(a,b):
    return (a.shape==b.shape and a.dtype==b.dtype and a.tobytes()==b.tobytes())
def data(path):return pd.read_csv(path,keep_default_na=False,float_precision='round_trip')
def read(f):return np.load(f,allow_pickle=False)
def check(label,x,y):
    assert same(x,y),label
    equality.append(dict(pair=label,shape=str(x.shape),equal_bytes=True,max_abs=np.max(abs(x-y))))
def score_edge(name,file,group,n,q,control=False,dx=0,guard=0,steps=None,low=None):
    assert name not in results and np.isfinite(q).all() and q.shape==(201,4,4)
    origin=past[1300].copy();origin[3,0]+=dx
    assert same(q[0],origin),(name,q[0]-origin)
    assert guard==0
    if steps is not None and n>0:assert steps==200*n
    v=np.array([vcorr(lib,p,[float(i>0 and not control)]) for i,p in enumerate(q)])
    r,d=clock(q);rv,dv=clock(v)
    row=dict(id=name,group=group,N=n,cut=1500,steps=steps if steps is not None else 200*n,guard=int(guard),dx_requested=dx,dx_actual=q[0,3,0]-past[1300,3,0],**r,**{'v_'+k:val for k,val in rv.items()})
    row.update(max_phys_shift=np.max(abs(d-dv)),source=file.relative_to(S.parent.parent).as_posix())
    for i in [1301,1303,1422,1423,1424,1476,1477,1478]:
        row['a'+str(i)]=d[i-1300]
    states[name]=q
    paths[name]=pd.DataFrame(dict(id=name,edge=edge,angle=d,physical=dv,x=q[:,3,0],y=q[:,3,1],px=q[:,3,2],py=q[:,3,3]))
    paths[name]['xl']=0. if low is None else low[:,0]
    paths[name]['yl']=0. if low is None else low[:,1]
    results[name]=row
    return row
def table_check(r,t):
    assert int(t.cutoff_seg)==1500 and not t.escaped
    for a,b in [('T','raw'),('sign','direction'),('med','med3'),('pers','persist3'),('v_T','phys_raw'),('v_med','phys_med3'),('v_pers','phys_persist3'),('returns','n_return_entries')]:
        assert r[a]==int(t[b]),(r['id'],a,r[a],t[b])
    assert r['back']==' '.join(map(str,ast.literal_eval(t.return_edges)))
    diffs=[abs(r[k]-float(t[u])) for k,u in [('peak','peak_abs_deg'),('end','theta_end_deg')]+[('a'+str(x),'theta_'+str(x)+'_deg') for x in [1301,1303,1476,1477,1478]] if u in t]
    checks.append(dict(id=r['id'],event_match=True,largest_angle_discrepancy_deg=max(diffs),phys_shift_discrepancy_deg=abs(r['max_phys_shift']-t.max_abs_phys_minus_can_deg) if 'max_abs_phys_minus_can_deg' in t else ''))
    assert max(diffs)<1e-7,(r['id'],diffs)
# A1. Old archives and a separate, already published return.
cross=OLD11/'cross-review'
for _,t in data(N/'a1_archive_rescore.csv').iterrows():
    n=int(t.n_steps_seg);m=t['mode'];f=S.parent.parent/t.source_file
    assert hashlib.sha256(f.read_bytes()).hexdigest()==t.source_sha256
    z=read(f); assert str(z['status'])=='ok'
    r=score_edge(f'archive_{m}_{n}',f,'A1_archive',n,z['states'],guard=z['bad'])
    table_check(r,t)
for n in grid:
    for lft,rgt in [('mass','both'),('w10','tracer')]:
        names=[f'archive_{a}_{n}' for a in (lft,rgt)]
        first,second=[read(S.parent.parent/results[k]['source']) for k in names]
        for k in ('states','dense','fine'):
            check('archive '+lft+' vs '+rgt+' '+str(n)+' massive '+k,first[k][...,:3,:],second[k][...,:3,:])
for _,t in data(N/'a1_codex_replay.csv').iterrows():
    n=int(t.n_steps_seg);m=t['mode']
    f=N/'a1_replay_states'/f'codex_replay_{m}_{n}.npz';z=read(f)
    key=f'replay_{m}_{n}';orig=read(cross/'extra'/f'{m}_{n}.npz')
    for k in ('states','clock','stats'):check(key+' vs original '+k,z[k],orig[k])
    for k in ('edges','fine','dense'):assert z['same_'+k+'_vs_archive']
    table_check(score_edge(key,f,'A1_replay',n,z['states'],guard=z['bad']),t)
f=OLD11/'neon/data/p1_states/p1_1300_ramp050_m025_tol145.npz';z=read(f)
r=score_edge('tol145',f,'A1_distinct',0,z['states'],guard=z['guard_hits'],steps=int(z['n_accept']))
assert r['T']==1431 and r['sign']==-1 and r['back']=='1477'
# Neon independent A1 and A2; no common B ephemeris.
for part,col in [('a1','mode'),('a2','arm')]:
    for _,t in data(N/(part+'_neon_events.csv')).iterrows():
        m=t[col];n=int(t.n_steps_seg);key=part+'_neon_'+m+'_'+str(n)
        f=N/(part+'_neon_states')/(key+'.npz');z=read(f)
        assert not z['seg_guards'].any() and int(z['homothety_kicks'])==400
        if m!='base':
            width=.10 if part=='a1' else (.25 if m[0]=='q' else .5)
            assert int(z['span_steps'])==round(width*n) and int(z['left_step'])==round((.5-width*.5)*n)
            if part=='a2':assert abs(z['shape_eps']-float(t.eps))<1e-15
        table_check(score_edge(key,f,'A1_independent' if part=='a1' else 'A2_N',n,z['states'],m=='base',guard=z['guard_hits'],steps=int(z['total_steps'])),t)
for n in grid:
    for x,y in [('mass','both'),('ordinary','planet')]:
        check(f'Neon independent {x} vs {y} {n} massive edges',states[f'a1_neon_{x}_{n}'][:,:3],states[f'a1_neon_{y}_{n}'][:,:3])
# Original shape data, including the four deformed ramps per grid.
arm11={'base':'part1/base','qcos':'part1/quarter','hcos':'part1/ramp50'}
for t in ['minus','plus']:
    arm11['q'+t]='part2/'+t+'_quarter';arm11['h'+t]='part2/'+t+'_ramp50'
for n in (48000,96000):
    for m,b in arm11.items():
        f=OLD11/'codex'/(b+'_'+str(n)+'.npz');z=read(f)
        score_edge(f'a2_codex_{m}_{n}',f,'A2_C',n,z['states'],m=='base',guard=z['bad'])
pd.DataFrame(equality).to_csv(A/'equality.csv',index=False)
print('A1 and A2',len(results),len(equality),'identity checks')
# B. Always read the official massive high words at the 201 edges.
for tab,folder,group in [('b_common_ep_double_events','b_states','B_N'),('b_segregated_ep_extended','b_segregated_states','B_ext'),('b_perturbation_ftle','b_segregated_states','B_dx')]:
    for _,t in data(N/(tab+'.csv')).iterrows():
        name=t.tag;f=N/folder/(name+'.npz');z=read(f);n=int(t.n_steps_seg)
        assert t.bg_label==str(z['bg_label']) and int(z['n_steps_seg'])==n and t.use_kahan==int(z['use_kahan'])
        p=z['planet_edges'];dense=z['planet_dense'];fine=z['planet_fine0']
        assert same(dense[:,-1,:],p[1:]) and dense.shape==(200,64,4) and np.isfinite(dense).all()
        assert same(fine[0],p[0]) and same(fine[-1],p[1]) and fine.shape==(3201,4) and np.isfinite(fine).all()
        assert not z['seg_guards'].any() and int(z['guard_hits'])==0 and int(z['total_steps'])==t.total_steps
        assert float(z['dw10'])==(0 if t.arm=='base' else -1)
        q=np.concatenate((bg,p[:,None,:]),axis=1)
        r=score_edge(name,f,group,n,q,t.arm=='base',dx=float(z['dx0_AU']),guard=z['guard_hits'],steps=int(z['total_steps']))
        r.update(arm=t.arm,solver=t.solver,kahan=t.use_kahan,bg_label=t.bg_label)
        table_check(r,t)
for _,t in data(C/'events.csv').iterrows():
    m=t.arm;n=int(t.n);name=f'{m}_{n}';f=C/'data'/(name+'.npz')
    z=read(f);stat,series,st=score(f,lib)
    assert stat['guard']==0 and not stat['timeout'] and stat['check_T']==stat['T']
    assert all(stat[k]==t[k] for k in ['T','sign','returns','med','pers','v_T','v_returns','v_sign','stop','steps'])
    q=np.concatenate((bg,st[:,None,:,0]),axis=1)
    r=score_edge(name,f,'B_C',n,q,m=='control',guard=t.guard,steps=t.steps,low=st[:,:,1])
    r.update(arm='base' if m=='control' else 'w10',solver='DOP853-W' if m=='W' else 'DOP853',kahan=int(m in ('K','W')),bg_label='ep_double')
    for k in ('sign','T','med','pers','returns','v_T','v_sign','v_returns'):assert r[k]==t[k]
    ref=data(C/'edges.csv');ref=ref[(ref.arm==m)&(ref.n==n)]
    assert np.max(abs(ref.angle.to_numpy()-paths[name].angle.to_numpy()))<1e-7
    checks.append(dict(id=name,event_match=True,largest_angle_discrepancy_deg=np.max(abs(ref.angle.to_numpy()-paths[name].angle.to_numpy())),phys_shift_discrepancy_deg=abs(r['max_phys_shift']-t.max_dv_angle)))
ev=pd.DataFrame(results.values())
assert len(ev)==90
ev.to_csv(A/'events.csv',index=False)
pd.DataFrame(checks).to_csv(A/'sealed-comparison.csv',index=False)
pd.concat(paths.values()).to_csv(A/'curves.csv.gz',index=False,compression=dict(method='gzip',mtime=0))
print(ev.groupby(['group','sign','T','back']).size())
print('Max difference vs reported angles',max(x['largest_angle_discrepancy_deg'] for x in checks))
# Cross-program and internal comparisons. A signed gap is left minus right.
pairs=[]
def pair(label,k1,k2):
    r,s=results[k1],results[k2]
    p,q=paths[k1],paths[k2]
    assert r['cut']==s['cut']==1500
    da=(p.angle-q.angle).to_numpy()
    dr=np.hypot((p.x-q.x)+(p.xl-q.xl),(p.y-q.y)+(p.yl-q.yl)).to_numpy()
    def over(z):
        idx=np.flatnonzero(abs(da)>z)
        return 1300+int(idx[0]) if len(idx) else ''
    def gap(key,buffer=0):
        u,v=r[key],s[key];cut=1500-buffer
        if u<0 and v<0:return 'both_censored'
        if u<0:return '>'+str(cut-v)
        if v<0:return '<'+str(u-cut)
        return u-v
    row=dict(test=label,first=k1,second=k2,cut=1500,T1=r['T'],T2=s['T'],sign1=r['sign'],sign2=s['sign'],gap=gap('T'),med=gap('med',1),persist=gap('pers',2),physical=gap('v_T'),returns1=r['back'],returns2=s['back'],dr1301_AU=dr[1],dr1303_AU=dr[3],d1301=da[1],d1303=da[3],over1=over(1),over10=over(10),over90=over(90),d1423=da[123],dr1423_AU=dr[123],d1500=da[-1],peak=max(abs(da)),peak_edge=1300+int(abs(da).argmax()))
    pairs.append(row)
    return row,dr
def rn(n,mode,solver='rk8_d',arm='w10',ep='epdbl'):return f'b_{arm}_{solver}_{mode}_{ep}_{n}'
for n in grid:
    for c,m,algo,arm in [('control','ord','rk8_d','base'),('P','ord','rk8_d','w10'),('K','kahan','rk8_d','w10'),('W','ld','rk8_ld','w10'),('P','ord','gl6_d','w10'),('K','kahan','gl6_d','w10')]:
        pair('B_cross' if c!='W' else 'B_wide_context',f'{c}_{n}',rn(n,m,algo,arm))
    for a,b in [('P','K'),('K','W'),('P','W')]:pair('B_C',f'{a}_{n}',f'{b}_{n}')
    for m in ['ord','kahan']:pair('B_N_families',rn(n,m),rn(n,m,'gl6_d'))
    for a in ['rk8_d','gl6_d']:pair('B_N',rn(n,'ord',a),rn(n,'kahan',a))
    pair('A1_archive',f'archive_mass_{n}',f'archive_both_{n}')
    pair('A1_archive',f'archive_w10_{n}',f'archive_tracer_{n}')
    pair('A1_replay',f'replay_mass_{n}',f'replay_both_{n}')
    for x,y in [('mass','both'),('ordinary','planet')]:
        pair('A1_independent',f'a1_neon_{x}_{n}',f'a1_neon_{y}_{n}')
    pair('extended_background',rn(n,'ld','rk8_ld'),rn(n,'ld','rk8_ld',ep='epext'))
for c in ['control','P','K','W']:pair('B_step_C',f'{c}_96000',f'{c}_128000')
for a,m in [('rk8_d','ord'),('rk8_d','kahan'),('rk8_ld','ld'),('gl6_d','ord'),('gl6_d','kahan')]:
    pair('B_step_N',rn(96000,m,a),rn(128000,m,a))
pair('extended_step',rn(96000,'ld','rk8_ld',ep='epext'),rn(128000,'ld','rk8_ld',ep='epext'))
for _,t in data(N/'b_perturbation_ftle.csv').iterrows():
    r,dr=pair('changed_initial_x',t.tag,t.ref_tag)
    span=np.arange(45,106)
    tau=1/np.polyfit((span-45)*H,np.log(np.maximum(dr[span],1e-30)),1)[0]
    r['effective_yr_1345_1405']=tau
    assert abs(tau-t.ftle_burst_1345_1405_yr)<.006
# Recheck all 6 contrasts for all 4 archives, without treating ties as effects.
shapes=[]
for _,t in data(N/'a2_neon_directions.csv').iterrows():
    r={'left':t.left,'right':t.right}
    signs=[]
    for side,ns in [('codex',[48000,96000]),('neon',grid)]:
        for n in ns:
            name=f'a2_{side}_'
            x,y=[results[name+m+'_'+str(n)] for m in (t.left,t.right)]
            assert x['sign']==y['sign']==-1
            dt=x['T']-y['T']
            r[side+str(n)]=dt; signs.append(int(np.sign(dt)) if abs(dt)>1 else 0)
    assert len(set(signs))==1 and signs[0]==t.robust_sign_neon==t.codex_robust_sign
    assert len(set(list(r.values())[2:]))==1
    r.update(years=dt*H,robust_sign=signs[0])
    shapes.append(r)
pd.DataFrame(shapes).to_csv(A/'shape-effects.csv',index=False)
pd.DataFrame(pairs).to_csv(A/'pairs.csv',index=False)
# Shape symmetry and maximum departure from half cosine. Numerical checks augment the exact identities.
u=np.linspace(0,1,100001);x=.5*(1-np.cos(np.pi*u));z=2*x-1
for eps in [-.3,0,.3]:
    F=x+eps*x*(1-x)*z**3
    deriv=np.pi*.5*np.sin(np.pi*u)*(1+eps*(1.5*z*z-2.5*z**4))
    assert np.max(abs(F+F[::-1]-1))<1e-14 and abs(F[len(u)//2]-.5)<1e-15 and F[0]==0 and F[-1]==1
    assert abs(np.trapezoid(F,u)-.5)<1e-14 and np.all(deriv>=0) and abs(deriv.max()-np.pi/2)<1e-14 and np.max(np.abs(deriv[[0,-1]]))<1e-14
    assert abs(max(abs(F-x))-abs(eps)*.1*(.6**1.5))<1e-10
print('Same edge, sign and returns across clocks:',all((r['T']==r['med']==r['pers']==r['v_T']==r['v_med']==r['v_pers'] and r['back']==r['v_back'] and r['sign']==r['v_sign']) for r in results.values()))
print('Checked',len(pairs),'pairs, 6 shape contrasts, H=',H)
