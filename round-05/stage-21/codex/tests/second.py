"""Fresh scalar rescore of the primary stacks with extended precision, without the production scorer."""
import numpy as np,os,csv,hashlib
from pathlib import Path
R=Path(os.environ['R']);stage=R/'round-05/stage-21/shared'
dtype=np.longdouble
assert np.finfo(dtype).nmant>=63
read=lambda path:list(csv.DictReader(Path(path).open()))
def sha(x):return hashlib.sha256(x).hexdigest()
zpoints={r['id']:r for r in read(stage/'starts.csv')}
def vector(r,k):return np.array([float.fromhex(r[k+'_'+e])for e in ['x','y','px','py']],dtype)
sc=np.array([.3,.3,2*np.pi/np.sqrt(.3),2*np.pi/np.sqrt(.3)],dtype)
lookup={(x['id'],x['arm'],x['n'],x['kind'],x['window']):x for x in read('observations.csv')}
mats=[];quality=[]
norm=lambda v:np.sqrt(np.sum(v*v,dtype=dtype))
for job in read('runs.csv'):
    name=job['run'];j=job['id'];r=zpoints[j]
    assert job['id'] in zpoints
    n=vector(r,'n');t=vector(r,'t');v=vector(r,'v')
    alpha=dtype(float.fromhex(r['alpha_hex']));d0=vector(zpoints['j'+r['center']+'_ref'],'v')
    if job['path']:
        p=R/job['path'];assert sha(p.read_bytes())==job['file_hash']
        assert sha((R/job['s20']).read_bytes())==job['sha20']
    if job['executed']=='1':
        with np.load('raw/'+name+'.npz')as f:
            assert f['code']==int(job['rc'])and int(f['complete'])==int(job['stopped'])
            a=f['samples']
            assert np.array_equal(f['start'][0],vector(r,'z'))
    else:
        with np.load(p)as f:a=f['half'].reshape(20,256,6,4)if 'half'in f else f['samples']
    assert sha(a.tobytes())==job['sample_hash']
    if len(a)<20:continue
    for k in ['1740','late','1730','full']:
        u=a.reshape(5120,6,4)[{'1740':slice(-1,None),'late':slice(-1280,None),'1730':slice(2559,2560),'full':slice(None)}[k]].astype(dtype)
        m=u[:,1:5]/sc
        def mul(d):return np.sum(m*d[None,:,None],axis=1)
        for frame in ['carry','fixed']:
            if frame=='carry':
                A=mul(t*np.sqrt(1-alpha**2));B=mul(n*alpha);col=u[:,5]/sc
            else:
                val=np.sum(d0*n);B=mul(n*val);A=mul(d0-n*val);col=mul(d0)
            x=lookup.get((j,job['arm'],job['n'],frame,k))
            if not x:continue
            s=np.sqrt(dtype(len(A)));la,lb=norm(A),norm(B);rho=norm(A+B)/(la+lb)
            q=np.log(la)-np.log(lb);G=norm(col)/s
            diff=lambda z,key:float(abs(z-dtype(x[key])))
            mats.append(dict(run=name,window=k,kind=frame,err_q=diff(q,'q'),err_rho=diff(rho,'rho'),err_G=diff(G,'G'),same_flag=(rho<=.02)==(x['near']=='True')))
def out(file,a):
    with open(file,'w')as f:
        w=csv.DictWriter(f,a[0]);w.writeheader();w.writerows(a)
out('tests/second.csv',mats)
print('Extended precision rescore',len(mats),'matched cases')
for field in ['err_q','err_rho','err_G']:
    print(field,max(x[field]for x in mats))
print('Flag differences',sum(not x['same_flag']for x in mats))
