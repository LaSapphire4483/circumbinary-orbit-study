"""Verify borrowed endpoint bytes, nesting and timing independently of the integration code."""
import numpy as np,hashlib,os,csv
from pathlib import Path
root=Path(os.environ['R'])/'round-05'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
timing=list(csv.DictReader(open('timing.csv')))
centres=list(csv.DictReader((root/'stage-18/shared/centers.csv').open()))
scales=np.array([.3,.3,2*np.pi/np.sqrt(.3),2*np.pi/np.sqrt(.3)])
def directory(j,n,k):
    return root/'stage-19/codex/raw'/f'{k}_{j}_{n}.npz'
def hvec(j,key):
    return np.array([float.fromhex(centres[j][key+'_'+s])for s in ['x','y','px','py']])
state=(root/'stage-18/shared/states.bin').read_bytes()
assert hashlib.sha256(state).hexdigest()=='eb697814d922a8c93183a436b563d54e29210c1c59b687c7c0fbe3aafd21eef1'
for j in range(4):
    for n in (96000,128000):
        with np.load(f'raw/pair_{j}_{n}.npz')as z:
            st=z['initial']
            assert st[:4].tobytes()==state[33*j*32:33*j*32+32]
            assert not st[72:].any()
            for k,model in enumerate(['Y','Yminus10']):
                p=directory(j,n,model)
                assert sha(p)==str(z['inputs'][k])
                with np.load(p)as b:
                    for ix in range(3):assert st[24*ix:24*ix+24].tobytes()==b['initial'].tobytes()
                    raw=b['samples']
                    assert hashlib.sha256(raw.tobytes()).hexdigest()==z['hash20'][k]
                    if j<2 or k:continue
                    x=z['common'];native=z['native']
                    old=np.vstack([raw[8,-1:,:,:],b['extra'].reshape(-1,6,4)])
                    assert old[:,0].tobytes()==x[::5,:4].tobytes()
                    assert (old[:,5]/scales).tobytes()==x[::5,12:16].tobytes()
                    a=float(centres[j]['alpha']);T=hvec(j,'t');N=hvec(j,'n')
                    maps=old[:,1:5,:].astype(np.longdouble)/scales
                    for v,f,i in [(T,np.sqrt(1-a*a),4),(N,a,8)]:
                        resp=np.einsum('kij,i->kj',maps,v)*f
                        assert np.max(np.abs(resp-x[::5,i:i+4]))<2e-11
                    for sample,r in [(x,32000),(native,n)]:
                        ix=np.arange(len(x))if r==32000 else np.r_[23*n//100:29*n//100+1,95*n//100:101*n//100+1]
                        D=sample[:,12:16].astype(np.longdouble);sq=np.sum(D**2,axis=1)
                        i=ix[int(np.argmin(sq))]
                        a2=np.sum(sample[:,4:8].astype(np.longdouble)**2,axis=1)
                        b2=np.sum(sample[:,8:12].astype(np.longdouble)**2,axis=1)
                        change=(np.diff(np.sign(a2-b2))!=0)&(np.diff(ix)==1)
                        assert change.sum()==1
                        l=ix[np.flatnonzero(change)[0]]
                        t=next(o for o in timing if int(o['center'])==j and int(o['n'])==n and int(o['rate'])==r)
                        assert int(t['i'])==i and abs(1729+l/r-float(t['left']))<1e-11
                        assert abs((i-l)*15.496846586151104*365.25/r-float(t['lag_max']))<1e-10
                        assert abs(np.sqrt(min(sq))/float(t['G'])-1)<1.e-12
print('All 16 endpoint byte references, handoff inputs, old dense grids and eight fine timing checks passed')
