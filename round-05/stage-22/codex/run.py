"""Round 5 Stage 22. Four directly advanced perturbations for every new phase."""
from engine import *
from functools import lru_cache
import concurrent.futures as pool
P=Path(os.environ['P']);shared=Path(os.environ['E'])
jobs=list(csv.DictReader((shared/'plan.csv').open()))
spec={k['id']:k for k in csv.DictReader((shared/'starts.csv').open())}
starts22=np.fromfile(shared/'starts.bin','<f8').reshape(18,8,4)
prior={r['run']:r for r in csv.DictReader((P/'runs.csv').open())}
def point(key):return starts22[int(spec[key]['offset'])//256]
def ab(key):return tuple(float.fromhex(spec[key][w+'_hex']) for w in ['alpha','beta'])
def initial22(key):
    arr=point(key)
    return np.vstack([arr[0],np.diag(units),arr[4:]*units])
windows={str(n):slice((n-1720)*256,(n-1720)*256+1) for n in range(1720,1741)}
windows.update(late=slice(3841,5121),full=slice(1,5121))
def old(name):
    item=prior[name]
    if item['executed']=='1':
        f=P/'raw'/(name+'.npz')
    else:
        f=R/item['path'];assert sha(f.read_bytes())==item['file_hash']
    with np.load(f) as r:a=r['samples']
    assert a.shape==(20,256,6,4) and sha(a.tobytes())==item['sample_hash']
    return a
def prior_forecast():
    # Before new integrations. Change only the normal weight on the old zero-shift response.
    out=[]
    for key,row in spec.items():
        if row['old_id']:continue
        b=ab(key)[1];center='j'+row['center']+'_ref'
        x=point('j'+row['center']+'_z0')
        for n in [96000,128000]:
            arms=[]
            for ar in ['r00','r32']:
                tab=old(f'{center}_{n}_{ar}').reshape(-1,6,4)
                M=(tab[:,1:5]/units).transpose(0,2,1)
                A=np.sqrt(1-b*b)*(M@x[2]);B=b*(M@x[1])
                vals={}
                for w in ['1730','1740','late','full']:
                    sl=windows[w];u,v=A[sl.start-1:sl.stop-1],B[sl.start-1:sl.stop-1]
                    g=np.linalg.norm(u+v)
                    vals[w]=(g/(np.linalg.norm(u)+np.linalg.norm(v)),g/np.sqrt(len(u)))
                arms.append(vals)
            for w in vals:
                (r,g),(s,h)=[k[w]for k in arms]
                out.append(dict(id=key,window=w,n=n,rho0=r,rho1=s,G0=g,G1=h,drho=s-r,dG=(h-g)/(h+g)))
    a=pd.DataFrame(out).to_csv(index=False).encode()
    f=Path('forecast.csv')
    if f.exists():assert f.read_bytes()==a
    else:f.write_bytes(a)
    print('Frozen zero-offset forecast',len(out),sha(a),flush=True)
def inputs():
    assert len(jobs)==len(set(r['run']for r in jobs))==72
    assert sum(bool(r['reference'])for r in jobs)==24
    assert len(spec)==18
    for name,row in spec.items():
        block=point(name)
        assert sha(block.tobytes())==row['sha256']
        assert same(block,np.array([[float.fromhex(row[k+'_'+suffix]) for suffix in ['x','y','px','py']] for k in ['z','n','t','u','T','W','J','F']]))
        z,n,t,u=block[:4];a,b=ab(name)
        assert np.max(abs(norm(block[1:])-1))<2e-14 and max(abs(n@t),abs(n@u))<2e-14
        assert same(block[-1],v0[int(row['center'])])
        for v,w,d in zip(block[4:],[a,b,a,b],[t,t,u,u]):
            assert norm(v-n*w-np.sqrt(1-w*w)*d)<2e-14
        x,y,p,q=z-cm;r=np.hypot(x,y);aa=1/(2/r-(p*p+q*q)/mu);h=x*q-y*p
        e=np.hypot(q*h/mu-x/r,-p*h/mu-y/r);s=(x*p+y*q)/np.sqrt(mu*aa)
        ma=np.degrees(np.arctan2(s,1-r/aa)-s)
        ref=spec['j'+row['center']+'_z0']
        assert abs(aa-float(ref['a']))<1e-13 and abs(e-float(ref['e']))<1e-13
        assert abs(ma-float(ref['M_deg'])-float(row['dM_deg']))<1e-10
        assert abs(np.degrees(np.arctan2(-p*h/mu-y/r,q*h/mu-x/r))-float(ref['varpi_deg']))<1e-10
    print('Inputs and orbital differences verified',flush=True)
def getlib():
    lib=ct.CDLL(str(work/'four.so'))
    lib.stage22.argtypes=[ptr,i,i,i,i]+[ptr]*6
    return lib
@lru_cache(None)
def block(k):return grid(1720+k)
def one(lib,z,j,k):
    a=np.zeros((256,9,4));audit=np.zeros(5)
    rc=lib.stage22(address(block(k)),int(j['n']),32*int(j['remove']),k,256,*map(address,[A,B,C,z,a,audit]))
    if not rc:
        assert same(z,a[-1]) and int(audit[4])==int(j['n']) and np.isfinite(a).all()
        assert audit[0]<=.44**2 and audit[1]<=.21**2 and 0<audit[2]<=audit[3]<5
    return rc,a,audit
def pilot():
    inputs();lib=getlib()
    assert read(work/'local_check.csv').best.max()<1e-6 and read(work/'pilot.csv').matrix.max()<1e-7
    for j in jobs:
        if int(spec[j['id']]['tick'])!=0:continue
        z=initial22(j['id'])
        rc,a,d=one(lib,z,j,0)
        x=old(j['reference'])[0]
        err=np.max(abs(x-a[:,:6]))
        print(j['run'],rc,err,flush=True)
        assert not rc and err<1e-8
    prior_forecast()
def integrate(j,lib):
    tic=time.monotonic()
    z=initial22(j['id']);s=z.copy();arr=[];checks=[]
    for k in range(20):
        rc,b,d=one(lib,z,j,k);checks.append(d)
        if rc:break
        arr.append(b)
    a=np.array(arr).reshape(-1,256,9,4);aud=np.asarray(checks)
    ref=j['reference'];exact=False;error=''
    if ref:
        x=old(ref)[:len(a)];exact=same(a[:,:,:6],x)
        if len(x):error=np.max(abs(x-a[:,:,:6]))
    data=a[:,:,6:] if exact else a
    path=Path('raw')/(j['run']+'.npz')
    with path.open('xb') as h:np.savez_compressed(h,initial=s,samples=data,audit=aud,rc=rc)
    return dict(**j,stop=1720+len(a),rc=rc,steps=int(sum(aud[:,4])),exact=int(exact),difference=error,emax=np.sqrt(max(aud[:,0])),hmax=np.sqrt(max(aud[:,1])),amin=min(aud[:,2]),amax=max(aud[:,3]),file=sha(path.read_bytes()),samples=sha(a.tobytes()),seconds=round(time.monotonic()-tic,3))
def produce():
    inputs();lib=getlib()
    for k in range(20):block(k)
    ordered=sorted(jobs,key=lambda j:(not bool(j['reference']),-int(j['n'])))
    with open('runs.csv','x')as f,pool.ThreadPoolExecutor(max_workers=4)as p:
        for idx,row in enumerate(p.map(lambda j: integrate(j,lib),ordered)):
            if not idx:w=csv.DictWriter(f,row.keys());w.writeheader()
            w.writerow(row);f.flush()
            print(time.strftime('%FT%T%z'),idx+1,row['run'],row['stop'],row['rc'],row['exact'],row['seconds'],flush=True)
if __name__=='__main__':{'pilot':pilot,'produce':produce}[sys.argv[1]]()
