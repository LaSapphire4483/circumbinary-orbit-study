"""Independent reconstruction of boundary clocks from the frozen state words."""
from kernels import *
import itertools,json
cs=lib('C');ne=lib('N')
hashes=[s[:64]for s in (P/'cells.sha256').read_text().splitlines()]
def read(p):return pd.read_csv(p,keep_default_na=False,float_precision='round_trip')
def table(rows,f):
    q=pd.DataFrame(rows);q.to_csv(A/f,index=False);return q
def el(p,gm=mu):
    x=p[:,0]+1j*p[:,1];v=p[:,2]+1j*p[:,3]
    r=abs(x);rv=(x.conj()*v).real;a=1/(2/r-(abs(v)**2)/gm)
    ecc=(x*(abs(v)**2-gm/r)-v*rv)/gm
    es=rv/np.sqrt(gm*a)
    M=np.angle((1-r/a)+1j*es)-es
    return abs(ecc),np.angle(ecc),a,M
def arg(x,b):
    cm=(b[:,0]+b[:,1])*.5
    e,w,a,M=el(x-cm);_,W,_,Z=el(b[:,2]-cm,mu*1.03)
    assert e.min()>1e-10
    return 2.*(w-W-Z)
angles=arg(hist[:,3],hist[:,:3])
past=np.degrees(np.unwrap(angles))
past-=np.median(past[(times>=6000)&(times<=12000)])
assert np.max(abs(past[times>6000]))<180
def offset(x,b):
    a=arg(x,b)
    assert np.max(abs(x[0]-start))==0
    return np.degrees(np.unwrap(a)-a[0])+past[-1]
def vel(x,b,arm,rate=1):
    # A common observer, using the public L20 field and independent angle extraction.
    if arm=='full':return x.copy()
    v=x.copy()
    r=x-b[:,:2].mean(axis=1);dx,dy=(b[:,1,:2]-b[:,0,:2]).T
    sep2=dx**2+dy**2;beta=np.arctan2(dy,dx)
    frac=.5*(1.-np.cos(np.pi*np.clip((np.arange(len(x))/rate-.45)*10.,0,1)))
    for j in range(1,len(x)):
        if frac[j]==0:continue
        w=State()
        for k,active in enumerate(bits[arm],10):
            if active:
                assert np.isfinite(cs.field(State(*r[j]),sep2[j],beta[j],k,20,ct.byref(w)))
                v[j,2:]+=frac[j]*np.array([w.x,w.y])
    return v
def events(d,v):
    result=[]
    for key,a,off,pad in [('T',d,0,0),('median',np.median(np.stack([d[:-2],d[1:-1],d[2:]]),axis=0),1,1),('persistent',d[:-2],0,2),('velocity',v,0,0)]:
        hit=abs(a)>180
        if key=='persistent':hit&=(abs(d[1:-1])>180)&(abs(d[2:])>180)
        ix=np.flatnonzero(hit & ~np.r_[False,hit[:-1]])
        r=np.flatnonzero(~hit & np.r_[False,hit[:-1]])
        def render(z):return ' '.join(map(str,z+1300+off))
        result.append(dict(clock=key,cut=1299+len(d)-pad,first=int(ix[0]+1300+off) if len(ix) else -1,
            sign=int(np.sign(a[ix[0]])) if len(ix) else 0,entries=render(ix),returns=render(r),
            n_return=len(r),peak=float(max(abs(a))),end=float(a[-1])))
    return result
def unpack(z,team,m,n):
    if team=='N':
        x,s=z['planet_edges'],z['planet_dense']
        assert z['total_steps']==m*n and not z['total_guards'] and not z['seg_guards'].any()
        assert np.all(z['seg_steps']==n) and z['n_steps_seg']==n
        if m==200:
            assert z['completed_segs']==200 and z['stop_seg']==1500 and not z['timeout'] and not z['seg_reasons'].any()
            assert z['left_step']==9*n//20 and z['span_steps']==n//10
    else:
        x,s=z['state'],z['dense']
        if m==200:
            assert not x[...,1].any() and not s[...,1].any()
            x,s=x[...,0],s[...,0]
        assert list(z['back'])==hashes[200-m:] and z['n']==n and not z['timeout']
        assert np.all(z['records'][:,0]==n) and not z['records'][:,1].any()
    assert x.shape==(m+1,4) and s.shape==(m,64,4) and np.isfinite(x).all() and np.isfinite(s).all()
    assert equal(x[1:],s[:,-1])
    return x,s
def audit_a():
    rows=[];sums=[];replays=[]
    ref=read(N/'data/a_32_rescore.csv')
    rev=read(B/'cross-review/events.csv').set_index('id')
    hand=np.fromfile(B/'shared/states.bin',dtype='<f8').reshape(2,4,4)
    seeds=['CP','CK','NP','NK']
    assert len(ref)==32
    for t in ref.itertuples():
        code=t.receiver[0].upper();seed=t.seed;n=t.n_steps_seg;add=t.cont_add
        ident=f'{code}_{seed}_{add}_{n}'
        z=load(D/t.source_file);x,dense=unpack(z,code,199,n)
        assert equal(x[0],hand[ns.index(n),seeds.index(seed)])
        x=np.vstack((start,x));d=offset(x,bd);dv=offset(vel(x,bd,'drop10'),bd)
        clocks=events(d,dv)
        assert [r['cut'] for r in clocks]==[1500,1499,1498,1500]
        assert [r['first']for r in clocks]==[t.raw,t.med3,t.persist3,t.phys_raw]==[t.raw]*4
        assert all(r['n_return']==0 and r['sign']==-1 for r in clocks)
        assert t.sign==-1 and not t.escaped and t.total_guards==0 and t.total_steps==199*n
        assert t.n_returns==t.phys_n_returns==0
        assert t.raw==rev.loc[ident,'T'] and abs(t.theta_1423_deg-rev.loc[ident,'a1423'])<=1e-9
        errs=[abs(d[i-1300]-getattr(t,'theta_'+str(i)+'_deg'))for i in [1422,1423,1424,1425,1426,1500]]
        assert max(errs)<1e-6
        row=dict(id=ident,code=code,seed=seed,n=n,add=add,T=clocks[0]['first'],sign=-1,med=clocks[1]['first'],pers=clocks[2]['first'],
            phys=clocks[3]['first'],returns=0,guard=0,steps=199*n,peak_error_deg=max(errs))
        row.update({'a'+str(i):d[i-1300] for i in [1422,1423,1424,1425,1426,1500]})
        rows.append(row)
        if code=='C' and seed.startswith('N'):
            q=load(N/f'data/a4_replay_states/codex_s13_replay_{seed}_{add}_{n}.npz')
            assert equal(q['state'],x[1:]) and equal(q['records'],z['records'])
            digest=sha(dense.tobytes())
            assert digest==str(q['dense_sha256'])==str(q['archive_dense_sha256'])
            assert 'dense' not in q and all(bool(q['same_'+i+'_bitwise'])for i in ('edges','dense','records'))
            replays.append(dict(id=ident,states=200,segments=199,raw_samples_held=False,sample_hash_ok=True,dense_sha256=digest))
    a=table(rows,'audit-a.csv').set_index('id');assert a.index.is_unique
    assert len(replays)==8
    table(replays,'a-replays.csv')
    print('A',len(rows),'alternate angle max discrepancy',max(a.peak_error_deg),'direct edge+stats and hash-only sample replays',len(replays))
    for n in ns:
        def four(key):
            return [a.loc[f'{p}_{s}_P_{n}',key]for s in ['CP','NP']for p in 'CN']
        did=lambda v:(v[3]-v[2])-(v[1]-v[0])
        h=hand[ns.index(n)];u=h[0]-h[2];dts=four('T');deg=four('a1423')
        sums.append(dict(n=n,CP_C=dts[0],CP_N=dts[1],NP_C=dts[2],NP_N=dts[3],did_T=did(dts),did_angle=did(deg),
             r_gap=np.linalg.norm(u[:2]),p_gap=np.linalg.norm(u[2:])))
        print('A four cells',n,dts,deg,'DiD',did(dts),did(deg),'gaps',np.linalg.norm(u[:2]),np.linalg.norm(u[2:]))
    table(sums,'a-effects.csv')
    for t in read(N/'data/a1_single_factor.csv').itertuples():
        def name(i):
            f,n,s,k=i.split('_');return f'{f[0].upper()}_{s}_{k}_{n}'
        u,w=[a.loc[name(i)]for i in (t.ref_path,t.alt_path)]
        assert u['T']==t.T_ref and w['T']==t.T_alt==1423 and abs(w.a1423-u.a1423-t.delta_theta1423_deg)<1e-6
    m=a[a['add']=='K'];k=m[m.seed.isin(['CK','NK'])]
    six=k[(k.code=='N')|(k.seed=='CK')]
    for t,z in zip(json.loads((N/'data/a3_k_sets.json').read_text())['sets'],[six,k,m]):
        names={f'{"neon" if w.code=="N" else "codex"}_{w.n}_{w.seed}_{w.add}' for w in z.itertuples()}
        assert set(t['members'])==names and abs(np.ptp(z.a1423)-t['spread_1423_deg'])<1e-6
        print('A K',len(z),'span',np.ptp(z.a1423),'minimum overshoot',-180-z.a1423.max())
    u=abs(a.loc['C_NK_K_128000','a1500']-a.loc['N_NK_K_128000','a1500'])
    print('A NK128',u,abs((u+180)%360-180))
if __name__=='__main__':audit_a()
