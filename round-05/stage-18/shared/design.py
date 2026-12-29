"""Stage 18 public inputs. Generate from archived boundary states only. No forward dynamics."""
from pathlib import Path
from decimal import Decimal as D,localcontext
import hashlib,csv,itertools,sys,tempfile
import numpy as np
here=Path(__file__).resolve().parent
f=here.parents[1]
def sha(x):return hashlib.sha256(x).hexdigest()
def norm(x):return np.linalg.norm(x,axis=-1)
def unit(x):return x/norm(x)
sc=np.array([.3,.3,2*np.pi/np.sqrt(.3),2*np.pi/np.sqrt(.3)])
u=np.fromfile(f/'stage-17/shared/starts.bin','<f8').reshape(8,4)[:4]
star=np.fromfile(f/'stage-15/shared/anchors.bin','<f8').reshape(-1,3,4,2)[220*65,:2,:,0]
cm=star.mean(axis=0)
def exact_a(x):
    with localcontext()as ctx:
        ctx.prec=64
        p,q,w,z=[D(float(v))-(D(float(a))+D(float(b)))/2 for v,a,b in zip(x,*star)]
        pi=D('3.1415926535897932384626433832795028841971693993751058209749445923')
        return D(1)/(2/(p*p+q*q).sqrt()-(w*w+z*z)/(4*pi*pi))
def vec(prefix,x):
    return {prefix+k:float(y).hex() for k,y in zip(('x','y','px','py'),x)}
def center(j):
    v=unit((u[j//2*2]-u[j//2*2+1])/sc)
    r,p=((u[j]-cm)/sc).reshape(2,2)
    a=.3/(2/norm(r)-p@p)
    grad=2*a*a/.3*np.r_[r/norm(r)**3,p]
    n=unit(grad);alpha=v@n;t=unit(v-alpha*n)
    flow=np.r_[n[2:],-n[:2]]
    w=flow-(flow@n)*n-(flow@t)*t
    assert norm(w)>1.e-3
    w=unit(w)
    assert np.max(abs(np.stack([n,t,w])@np.stack([n,t,w]).T-np.eye(3)))<1.e-12
    return n,t,w,v,alpha,norm(grad),a
def generate(dst):
    dst.mkdir(parents=True,exist_ok=True)
    coeff=[center(j)for j in range(4)]
    names=['C128_C','C128_N','N96_C','N96_N']
    meta=[];starts=[];pairs=[];jobs=[];buf=bytearray()
    for j,(n,t,w,v,x,g,a) in enumerate(coeff):
        # Same derivative of dimensional osculating semimajor axis as the other history.
        s=coeff[j^2][4]*coeff[j^2][5]/g
        assert 0<min(x,s)<=max(x,s)<1
        def mix(tau,fraction):return np.sqrt(1-fraction**2)*tau+fraction*n
        dirs=dict(direct=v,flat=t,flip=mix(t,-x),swap=mix(t,s),swaprev=mix(t,-s),normal=n,turn0=w,turn=mix(w,x))
        info=dict(center=j,seed=names[j].split('_')[0],source=names[j][-1])
        meta.append(dict(**info,a=a,g=g,alpha=x,swap_alpha=s,slope=g*x,swap_slope=g*s,**vec('n_',n),**vec('t_',t),**vec('w_',w)))
        def record(position,label,e,sign):
            data=position.astype('<f8').tobytes()
            r=dict(**info,direction=label,power=e,sign=sign,offset=len(buf),**vec('',position),sha256=sha(data))
            starts.append(r);buf.extend(data)
            for grid in [96000,128000]:
                jid=f'{names[j]}_{label}_{e}_{sign}_{grid}'
                jobs.append(dict(id=jid,**info,direction=label,power=e,sign=sign,offset=r['offset'],n=grid,start=1720,end=1740,steps=20*grid,phase='A' if label in ('direct','base')else 'B'))
            return r['offset']
        record(u[j],'base',0,0)
        for label,unit0 in dirs.items():
            assert abs(norm(unit0)-1)<1.e-12
            for e,eps in [(8,1.e-8),(7,1.e-7)]:
                mn=u[j]-(eps*unit0)*sc;pl=u[j]+(eps*unit0)*sc
                lo=record(mn,label,e,-1);hi=record(pl,label,e,1)
                d=(pl-mn)/sc;h=norm(d);err=norm(d/h-unit0)
                da=float(exact_a(pl)-exact_a(mn))
                assert err<1.e-7 and abs(h/(2*eps)-1)<1.e-7
                assert abs(da/h-g*(unit0@n))<1.e-7
                pairs.append(dict(**info,direction=label,power=e,minus=lo,plus=hi,step=h,angle_error_norm=err,target_da_per_step=g*(unit0@n),actual_da=da,actual_da_per_step=da/h,**vec('v_',unit0)))
    assert len(buf)==132*32 and len(starts)==132 and len(pairs)==64 and len(jobs)==len({r['id']for r in jobs})==264
    assert sum(j['steps']for j in jobs)==591360000
    assert len({r['sha256']for r in starts})==132
    for name,rows in [('centers',meta),('states',starts),('pairs',pairs),('plan',jobs)]:
        with (dst/(name+'.csv')).open('x',newline='')as z:
            out=csv.DictWriter(z,fieldnames=rows[0].keys(),lineterminator='\n')
            out.writeheader();out.writerows(rows)
    with (dst/'states.bin').open('xb')as z:z.write(buf)
    print('132 unique inputs, 64 signed pairs, 264 paths, 591360000 steps, sha256',sha(buf))
def verify():
    blob=(here/'states.bin').read_bytes()
    with tempfile.TemporaryDirectory()as d:
        generate(Path(d))
        for p in Path(d).iterdir():assert p.read_bytes()==(here/p.name).read_bytes(),p.name
    rows=list(csv.DictReader((here/'states.csv').open()))
    for row in rows:
        off=int(row['offset']);b=blob[off:off+32]
        assert sha(b)==row['sha256']
        assert b==np.array([float.fromhex(row[k])for k in ['x','y','px','py']],dtype='<f8').tobytes()
    for j,k in itertools.product(range(4),[96000,128000]):
        block=[r for r in rows if int(r['center'])==j and r['direction'] in ('base','direct')]
        a=np.stack([np.frombuffer(blob,'<f8',4,int(r['offset']))for r in block])
        assert a[0].tobytes()==u[j].tobytes()
        with np.load(f/f'stage-17/codex/diag/base{j}_{k}.npz',allow_pickle=False)as z:assert a[1:].tobytes()==z['edges'][0].tobytes()
        for team in ['codex','neon']:
            src=block[0];name=f"{src['seed']}_1720_{src['source']}_base_{k}.npz"
            path=f/f'stage-17/{team}/data'
            if team=='neon':path=path/'b1_states'
            with np.load(path/name,allow_pickle=False)as z:assert a[0].tobytes()==z['state'if team=='codex' else 'planet_edges'][0].tobytes()
    print('Exact regeneration, original centres and direct pairs verified')
if __name__=='__main__':
    if len(sys.argv)==1:verify()
    else:
        assert len(sys.argv)==3 and sys.argv[1]=='--generate'
        generate(Path(sys.argv[2]))
