"""Independent edge-angle checks from stored planet samples and fresh anchor reads."""
from pathlib import Path
from hashlib import sha256
import os,json,struct,csv
import numpy as np
import pandas as pd

p=Path(os.environ['EP12']).resolve()
def digest(q):return sha256(q.read_bytes()).hexdigest()
hz=(p/'cells.sha256').read_text().splitlines()
edges=np.fromfile(p/'anchors.bin',dtype='<f8').reshape(13001,3,4,2)[::65,:,:,0]
assert digest(p/'anchors.bin')=='93cb90f83ad87dcb386016f766df70b208c6ca5754fffc52ea50197de9b9bdf9'
assert digest(Path('inputs/states.bin'))=='c7e6d1e7c1a01802573f379ea021f3a8f12a2962e6d7e1df7d89a3f21d073399'
pre=np.load('inputs/pre1230_own_p09.npz',allow_pickle=False)['states']
last=np.load('inputs/p2_p09_L20_w11_1000_tol13.npz',allow_pickle=False)['states']
assert np.array_equal(pre[1230],last[0]) and np.array_equal(edges[0],last[70,:3])
history=np.vstack((pre[:1230],last[:71]))
h=json.loads(Path('inputs/v1_calibration.json').read_text())['t_end']/1500
assert h==15.496846586151104
table=pd.read_csv('events.csv',keep_default_na=False,dtype={'back':str,'crossings':str},float_precision='round_trip').set_index('id')
paths=pd.read_csv('edges.csv',float_precision='round_trip')
seeds={r['id']:struct.pack('<4d',*[float.fromhex(r[k]) for k in ['x','y','px','py']]) for r in csv.DictReader(open('inputs/states.csv'))}
def cmplx(q):
    z=q[...,0]+q[...,1]*1j;v=q[...,2]+q[...,3]*1j
    return z,v
def z_e(q,mu):
    z,v=cmplx(q)
    return -1j*v*(np.conj(z)*v).imag/mu-z/abs(z)
def times(q):
    cen=(q[:,0]+q[:,1])/2
    out=q[:,2]-cen;pl=q[:,3]-cen
    mu=4*np.pi**2
    xp=z_e(pl,mu)
    xo=z_e(out,mu*1.03)
    a0,b0=cmplx(out); g=1.03*mu
    a=1/(2/abs(a0)-abs(b0)**2/g)
    es=(np.conj(a0)*b0).real/np.sqrt(g*a)
    phi=np.angle(xo)+np.arctan2(es,1-abs(a0)/a)-es
    theta=np.rad2deg(np.unwrap(np.angle((xp*np.exp(-1j*phi))**2)))
    t=np.arange(len(theta))*h
    z=theta-np.median(theta[(t>=6000)&(t<=12000)])
    m=(abs(z)>180)&(t>6000)
    med=np.median(np.lib.stride_tricks.sliding_window_view(z,3),axis=1)
    def first(sel,shift):
        return int(np.flatnonzero(sel)[0])+shift if np.any(sel) else -1
    tm=first((abs(med)>180)&(t[1:-1]>6000),1)
    tp=first(m[:-2]&m[1:-1]&m[2:],0)
    crossings=np.flatnonzero(np.diff(m.astype(int))==1)+1;back=np.flatnonzero(np.diff(m.astype(int))==-1)+1
    t0=first(m,0);s=int(np.sign(z[t0])) if t0>=0 else 0
    assert tm<0 or int(np.sign(med[tm-1]))==s
    assert tp<0 or int(np.sign(z[tp]))==s
    return z[1301:],(t0,s,tm,tp,' '.join(map(str,crossings)),' '.join(map(str,back)))
checks=[]
for f in sorted(Path('data').glob('*.npz')):
    z=np.load(f,allow_pickle=False);stem=f.stem;row=table.loc[stem]
    q=z['state'];dense=z['dense'];r=z['records'];stop=int(z['stop'])
    assert seeds[f"{z['seed']}_{z['n']}"]==q[0].tobytes()
    assert stop==row.stop==1300+len(q)
    assert list(z['back'])==[v[:64] for v in hz[1:len(r)+1]]
    assert not r[:len(q)-1,1].any() and np.all(r[:len(q)-1,0]==int(z['n']))
    assert len(dense)==len(q)-1 and dense[:,-1].tobytes()==q[1:].tobytes()
    assert np.isfinite(dense).all()
    raw=np.concatenate([history,np.concatenate([edges[1:len(q)+1],q[:,None,:]],axis=1)])
    angle,events=times(raw)
    subset=paths[paths.id==stem]
    assert subset[['x','y','px','py']].to_numpy().tobytes()==q.tobytes()
    assert events==tuple(row[x] for x in ['T','sign','med','pers','crossings','back'])
    er=max(abs(subset.angle.to_numpy()-angle))
    assert er<1e-7
    checks.append((stem,er,len(q)))
assert len(set(x[0] for x in checks))==len(table)==16
pairs=pd.read_csv('pairs.csv',float_precision='round_trip',keep_default_na=False)
assert len(pairs)==64
for _,r in pairs.iterrows():
    a=paths[paths.id==r.left].set_index('edge');b=paths[paths.id==r.right].set_index('edge')
    c=min(a.index.max(),b.index.max());assert c==r.cut
    diff=a.angle.loc[:c]-b.angle.loc[:c]
    assert abs(diff).max()==r.peak
    for x in [1,10,90]:
        vals=diff[abs(diff)>x]
        assert (vals.index[0] if len(vals) else -1)==r['over'+str(x)]
print('Independent complex-orbit and edge checks passed for',len(checks),'paths and',len(pairs),'pairs.')
print('Largest independent angle residual in degrees',max(t[1] for t in checks))
