from pathlib import Path
import os,sys,itertools,subprocess
from itertools import product
C18,N18,F18,S18,SH,PRI,repo = [Path(os.environ[k])for k in ('C','N','F','S','H','P17','R')]
os.environ.update(P=str(repo),C=str(F18/'stage-15/codex'),N=str(F18/'stage-15/neon'),OLD=str(F18/'stage-14/neon'),SRC14=str(F18/'stage-14/codex'),A=str(F18/'stage-14/cross-review'))
sys.path.insert(0,str(Path(os.environ['L'])/'lib'))
from base import *
from replay import testprobes,run,grad
scale=np.array([.3,.3,2*np.pi/np.sqrt(.3),2*np.pi/np.sqrt(.3)])
def norm(x):return np.linalg.norm(x,axis=-1)
def rms(x):return float(np.sqrt(np.mean(x*x)))
plan=read(SH/'plan.csv')
starts=np.fromfile(SH/'states.bin',dtype='<f8').reshape(-1,4)
pairs=read(SH/'pairs.csv')
centres=read(SH/'centers.csv')
labels=['direct','flat','flip','swap','swaprev','normal','turn0','turn']
def raw(side,r):
    if side=='N':
        with load(N18/'data/states'/(r.id+'.npz'))as z:
            assert z['job_id']==r.id and z['phase']==r.phase and z['steps_per_seg']==r.n and z['start_seg']==1720 and z['stop_seg']==1740
            for k in ['center','seed','source','offset','power','sign','direction']:assert z[k]==getattr(r,k)
            assert (z['seg_steps']==r.n).all() and z['completed_segs']==20 and not z['seg_guards'].any() and not z['seg_reasons'].any()
            assert not(z['timeout'] or z['total_guards'] or z['guard_reason'])and z['total_steps']==r.steps
            x,y=z['planet_edges'],z['planet_dense']
    else:
        label='base'if r.direction=='base'else r.direction+str(r.center)
        with load(C18/f'data/{label}_{r.n}.npz')as z:
            ix=z['ids'].tolist().index(r.id)
            assert z['phase']==r.phase and z['n']==r.n and z['rows'][ix]*32==r.offset and not z['timeout']
            assert (z['stats'][:,ix,0]==r.n).all() and not z['stats'][:,ix,1].any() and max(z['stats'][:,ix,2])<=.44
            assert z['blocks'].tolist()==[cells[k]for k in range(1720,1740)]
            x,y=z['edges'][:,ix].copy(),z['dense'][:,:,ix].copy()
    assert x.shape==(21,4)and y.shape==(20,256,4)and equal(x[1:],y[:,-1])and equal(x[0],starts[r.offset//32])
    assert np.isfinite(y).all()and np.isfinite(x).all()
    return x,y
def oldbase(side,seed,source,n):
    path=PRI/('codex/data'if side=='C'else 'neon/data/b1_states')/f'{seed}_1720_{source}_base_{n}.npz'
    with load(path) as z:return (z['state'],z['dense'])if side=='C' else (z['planet_edges'],z['planet_dense'])
