from pathlib import Path
import os,sys
from itertools import product
C17,N17,F17,B16,S17,SH,L17=[Path(os.environ[k])for k in ('C','N','F','B','S','H','L')]
os.environ.update(P=str(S17),C=str(F17/'stage-15/codex'),N=str(F17/'stage-15/neon'),OLD=str(F17/'stage-14/neon'),SRC14=str(F17/'stage-14/codex'),A=str(F17/'stage-14/cross-review'))
sys.path.insert(0,str(L17/'lib'))
from base import *
from replay import testprobes,run,grad
scale=np.array([.3,.3,2*np.pi/np.sqrt(.3),2*np.pi/np.sqrt(.3)])
seeds=['C128','N96'];epochs=[1720,1800];epses=[1.e-8,1.e-7]
plan=list(csv.DictReader((SH/'plan.csv').open()))
def norm(x):return np.linalg.norm(x,axis=-1)
def rms(x):return np.sqrt(np.mean(x*x))
def old16(team,arm,seed,n):
    f,early,right=(B16/f'codex/data/{arm}_{seed}_{n}.npz','state','dense') if team=='C' else (B16/f'neon/data/b_states/b16_{arm}_{seed}_fut{n}.npz','planet_edges','planet_dense')
    with load(f) as z:
        assert int(z['stop'if team=='C' else 'stop_seg'])==1900 and not z['timeout']
        x,y=z[early],z[right];assert equal(x[1:],y[:,-1]) and len(x)==401
    return x,y
def raw(team,r):
    i,j,n=(int(r[k])for k in ('start','stop','steps_per_segment'));k=j-i
    root=C17/'data' if team=='C' else N17/'data'/(r['study'].lower()+'_states')
    with load(root/(r['id']+'.npz')) as z:
        if team=='C':
            assert all(z['plan_'+a]==v for a,v in r.items()) and z['stop']==j
            x,y=z['state'],z['dense'];st=z['stats']
            assert not st[:,1].any() and (st[:,0]==n).all() and len(st)==k and not z['timeout']
            assert list(z['blocks'])==[cells[u]for u in range(i,j)]
        else:
            assert all(str(z[a])==r[b]for a,b in zip('job_id seed source start_seg stop_seg steps_per_seg file_origin file_offset'.split(),'id seed source start stop steps_per_segment file offset'.split()))
            assert z['completed_segs']==k and z['valid_stop_seg']==j and z['total_steps']==k*n and z['dense_per_seg']==256
            assert not(z['seg_reasons'].any() or z['seg_guards'].any() or z['timeout'] or z['guard_reason'] or z['total_guards'])
            assert (z['seg_steps']==n).all() and z['arm']=='Y' and (z['dw10'],z['dw11'])==(0.,-1.)
            x,y=z['planet_edges'],z['planet_dense']
        assert x.shape==(k+1,4) and y.shape==(k,256,4) and equal(x[1:],y[:,-1])
        assert np.isfinite(x).all() and np.isfinite(y).all()
        assert equal(x[0],np.fromfile(SH/r['file'],dtype='<f8',offset=int(r['offset']),count=4))
    return x,y
def mainrows():
    for r in plan:
        if r['study']=='B1':
            yield (r['seed'],int(r['start']),r['source'],int(r['steps_per_segment'])),r
