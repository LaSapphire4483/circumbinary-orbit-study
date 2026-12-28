"""Post-seal verification only. No new orbit integration."""
from pathlib import Path
import os,sys,tempfile,hashlib,shutil,subprocess,ctypes as ct,csv,itertools
import numpy as np,pandas as pd
A=Path(__file__).resolve().parent;S=A.parent;O=S.parent/'stage-12';R=S.parents[1]
N=S/'neon';C=S/'codex';P=O/'shared';D=N/'data'
os.environ.update(EP12=str(P),SRC12=str(O/'codex'),PYTHONDONTWRITEBYTECODE='1')
sys.dont_write_bytecode=True
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def verify(base,f,full=False):
 files=set()
 for line in f.read_text().splitlines():
    h,w=line.split(None,1);p=(base/w).resolve()
    assert p.is_relative_to(S.parent) and p not in files and sha(p)==h,p
    files.add(p)
 if full:assert files=={p for p in f.parent.rglob('*') if p.is_file() and p!=f and '__pycache__' not in p.parts and p.suffix!='.so'}
 print(f.relative_to(R),len(files),sha(f))
for f in sorted(N.glob('seal*.txt')):verify(R,f,f.name=='seal_final.txt')
for f in (C,P,S/'shared',O/'codex'):verify(f,f/'MANIFEST.sha256',True)
verify(R,O/'neon/seal_final.txt')
verify(C,C/'raw.sha256')
assert sha(S/'shared/states.bin')=='c7e6d1e7c1a01802573f379ea021f3a8f12a2962e6d7e1df7d89a3f21d073399'
assert (C/'inputs/states.bin').read_bytes()==(S/'shared/states.bin').read_bytes()
subprocess.run([sys.executable,S/'shared/extract.py'],check=True)
tmp=tempfile.TemporaryDirectory();os.chdir(tmp.name)
for sub in ('inputs','src'):shutil.copytree(C/sub,sub)
sys.path.insert(0,str(C))
from analyze import H,bg,past,build,loadlib,clock,vcorr
from score import alt
build('flow');lib=loadlib('flow')
if os.getenv('CACHE12'):
 cache=Path(os.environ['CACHE12']);assert len((P/'cells.sha256').read_text().splitlines())==200
 subprocess.run(['sha256sum','--quiet','-c',P/'cells.sha256'],cwd=cache,check=True)
 for name,src,func in [('C',C/'src/restart.c','probe12'),('N',N/'src/restart_rk8_s13b.c','probe_ep_double')]:
    so=Path.cwd()/(name+'.so')
    subprocess.run(['sh',P/'compile.sh','-fPIC','-shared','-I',P,src,'-o',so],check=True)
    prob=getattr(ct.CDLL(str(so)),func)
    prob.argtypes=[ct.c_void_p,ct.c_int,ct.c_double,ct.c_int,ct.c_void_p];prob.restype=None
    last=None
    for k,(seg,n,i,c,*vals) in enumerate(list(csv.reader((P/'probes.csv').read_text().splitlines()))[1:]):
        if last!=seg:g=np.fromfile(cache/(seg+'.cells'),dtype='u1');last=seg
        out=np.zeros(12);prob(g.ctypes.data,int(i),float(c),int(n),out.ctypes.data)
        assert out.tobytes()==np.array(list(map(float.fromhex,vals))).tobytes()
    assert k==335
    print(name,'sampler 4032/4032, cache 200/200')
def load(p):return np.load(p,allow_pickle=False)
def table(p):return pd.read_csv(p,float_precision='round_trip',keep_default_na=False)
def eq(a,b):return a.shape==b.shape and a.dtype==b.dtype and a.tobytes()==b.tobytes()
def rescore(q,base):
 assert len(q)==201 and eq(q[0],past[1300,3])
 h=np.concatenate((bg,q[:,None,:]),1)
 v=np.array([vcorr(lib,z,[float(i>0 and not base)]) for i,z in enumerate(h)])
 a,d=clock(h);b,w=clock(v)
 assert a['T']==a['med']==a['pers']==b['T']==b['med']==b['pers']
 assert a['sign']==b['sign']==-1 and a['back']==b['back']=='' and a['crossings']==str(a['T'])
 err=max(max(abs(alt(h)[0]-d)),max(abs(alt(v)[0]-w)))
 assert err<1e-7
 return dict(**a,phys=b['T'],vreturn=b['back'],err=err,**{'a'+str(i):d[i-1300] for i in range(1422,1427)}),d,w
def confirm(r,t):
 assert r['T']==t.raw==t.med3==t.persist3==t.phys_raw and r['sign']==t.sign
 assert t.n_returns==0 and abs(r['end']-t.theta_end_deg)<1e-7
 for i in range(1422,1426):assert abs(r['a'+str(i)]-t[f'theta_{i}_deg'])<1e-7
def old(z):return z['state'][:,:,0] if 'state' in z else z['planet_edges']
arch=[];native=[];pert=[]
for _,t in table(D/'a1_archive_rescore.csv').iterrows():
 z=load(R/t.source_file);r,d,w=rescore(old(z),t.arm in ('control','base'));confirm(r,t)
 arch.append(dict(source=t.source_file,**r))
for _,t in table(D/'a1_codex_replay.csv').iterrows():
 z=load(D/'a1_codex_replay_states'/f'codex_s12_replay_{t.arm}_128000.npz');ref=load(O/'codex/data'/f'{t.arm}_128000.npz')
 for key in ('state','records'):assert eq(z[key],ref[key])
 assert z['same_dense_vs_archive'] and 'dense' not in z
 r,d,w=rescore(old(z),t.arm=='control');confirm(r,t)
 arch.append(dict(source='replay_'+t.arm,**r))
pd.DataFrame(arch).to_csv(A/'archive.csv',index=False)
for _,t in table(D/'a2_perturbation_audit.csv').iterrows():
 p=O/'neon/data';tag=t.tag
 v=old(load(p/'b_segregated_states'/(tag+'.npz')))
 other=old(load(p/('b_states' if 'epdbl' in tag else 'b_segregated_states')/(tag.split('_dx')[0]+'.npz')))
 delta=v-other;dr=np.linalg.norm(delta[:,:2],axis=1)
 assert not delta[0,1:].any()
 tau=1/np.polyfit(H*np.arange(61),np.log(dr[45:106]),1)[0]
 ulp=delta[0,0]/abs(np.spacing(other[0,0]))
 q=np.concatenate([bg,v[:,None,:]],1)
 T=clock(q)[0]['T']
 assert abs(tau-t.local_fit_1345_1405_yr)<.006 and ulp==t.realized_dx0_ulps and T==t.T_raw
 pert.append(dict(tag=tag,ulp=ulp,tau=tau,T=T))
pd.DataFrame(pert).to_csv(A/'perturbations.csv',index=False)
seeds=np.fromfile(S/'shared/states.bin',dtype='<f8').reshape(2,4,4)
E={};F={};series=[]
for n,src,add,owner in itertools.product([128000,96000],['CP','CK','NP','NK'],'PK','CN'):
 name=f'{src}_{add}_{n}';rid=f'{src}_{n}_to_{add}'
 seed=seeds[int(n==128000),['CP','CK','NP','NK'].index(src)]
 if owner=='N':
    z=load(D/'b_states'/('b13_'+rid+'.npz'));q=z['planet_edges'];s=z['planet_dense']
    assert int(z['n_steps_seg'])==n and int(z['start_offset'])==1 and int(z['use_kahan'])==(add=='K') and str(z['source_id'])==f'{src}_{n}'
    assert (z['seg_steps']==n).all() and not z['seg_guards'].any() and z['total_steps']==199*n
 else:
    z=load(C/'data'/(name+'.npz'));q=z['state'];s=z['dense'];assert not z['timeout'] and z['stop']==1500 and (z['records'][:,0]==n).all() and not z['records'][:,1].any()
 assert eq(q[0],seed) and eq(q[1:],s[:,-1]) and s.shape==(199,64,4) and np.isfinite(s).all()
 r,d,w=rescore(np.vstack([past[1300,3],q]),False)
 if owner=='N':confirm(r,table(D/'b_events.csv').set_index('run_id').loc[rid])
 else:
    t=table(C/'events.csv').set_index('id').loc[name];assert t['T']==r['T'] and t.sign==r['sign'] and abs(t.a1423-r['a1423'])<1e-7
 uid=owner+'_'+name
 if src==owner+add:
    m='ord' if add=='P' else 'kahan'
    ref=load(O/(f'codex/data/{add}_{n}.npz' if owner=='C' else f'neon/data/b_states/b_w10_rk8_d_{m}_epdbl_{n}.npz'))
    assert eq(old(ref)[1:],q) and eq(ref['dense'][1:,:,:,0] if owner=='C' else ref['planet_dense'][1:],s)
    native.append(uid)
 E[uid]=dict(id=uid,solver=owner,n=n,seed=src,add=add,steps=n*199,guard=0,cut=1500,**r)
 F[uid]=(q,d[1:],w[1:])
 series.append(pd.DataFrame(dict(id=uid,edge=np.arange(1301,1501),angle=d[1:],physical=w[1:],x=q[:,0],y=q[:,1],px=q[:,2],py=q[:,3])))
pd.DataFrame(E.values()).to_csv(A/'events.csv',index=False)
pd.concat(series).to_csv(A/'edges.csv.gz',index=False,compression={'method':'gzip','mtime':0})
print('A archives and replays',len(arch),'perturbations',len(pert),'B',len(E),'native exact 200 edges + 12736 dense per path',native)
pairs=[];factor=[];gaps=[]
def over(a,h):
 j=np.flatnonzero(abs(a)>h)
 return int(j[0])+1301 if len(j) else -1
for i,j in itertools.combinations(E,2):
 a,b=E[i],E[j]
 if a['n']!=b['n']:continue
 what=[k for k in ('seed','solver','add') if a[k]!=b[k]]
 if len(what)!=1:continue
 u,x,xv=F[i];v,y,yv=F[j]
 delta=u-v;d=x-y;dr=np.linalg.norm(delta[:,:2],axis=1);dp=np.linalg.norm(delta[:,2:],axis=1)
 r=dict(first=i,second=j,n=a['n'],factor=what[0],T1=a['T'],T2=b['T'],gap=a['T']-b['T'],common=1500,above1=over(d,1),above10=over(d,10),above90=over(d,90),peak=max(abs(d)),last=d[-1])
 for h in [1301,1302,1303,1422,1423,1424,1425,1426]:
    for key,val in [('da',d),('dr',dr),('dp',dp)]:r[key+str(h)]=val[h-1301]
 pairs.append(r)
 gaps.append(pd.DataFrame(dict(first=i,second=j,edge=np.arange(1301,1501),dr=dr,dp=dp,angle=d,physical=xv-yv)))
def effect(n,tag,ids):
 for t in ('T','a1423'):
    a,b,c,d=[E[v+'_'+str(n)][t] for v in ids]
    factor.append(dict(n=n,test=tag,metric=t,i=ids[0],j=ids[1],k=ids[2],l=ids[3],a=a,b=b,c=c,d=d,b_a=b-a,d_c=d-c,c_a=c-a,d_b=d-b,interaction=d-c-b+a))
for n in (128000,96000):
 for x,y in [('CP','NP'),('CP','CK'),('CK','NK'),('NP','NK')]:
    for add in 'PK':effect(n,'solver_by_input',[f'{m}_{s}_{add}' for s in (x,y) for m in 'CN'])
    for m in 'CN':effect(n,'addition_by_input',[f'{m}_{s}_{add}' for s in (x,y) for add in 'PK'])
 for s in ['CP','CK','NP','NK']:effect(n,'solver_by_addition',[f'{m}_{s}_{add}' for m in 'CN' for add in 'PK'])
pd.DataFrame(pairs).to_csv(A/'pairs.csv',index=False)
pd.DataFrame(factor).to_csv(A/'effects.csv',index=False)
pd.concat(gaps).to_csv(A/'gaps.csv.gz',index=False,compression={'method':'gzip','mtime':0})
print('pairwise comparisons',len(pairs))
