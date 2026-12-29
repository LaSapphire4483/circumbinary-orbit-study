"""Private post-seal Stage 16 audit. Use immutable inputs, and the prior common observer."""
import os,sys,hashlib
from pathlib import Path
def var(n):return Path(os.environ[n])
C16,N16,Q16,F16,L16=map(var,['C','N','Q','F','L'])
review15=F16/'stage-15/cross-review'
os.environ.update(C=os.environ['ARCH15'],N=os.environ['N15'],OLD=str(F16/'stage-14/neon'),P=os.environ['S'],A=str(F16/'stage-14/cross-review'))
sys.path.insert(0,str(L16/'audit15'))
from base import *
from measurements import crossings,checksafe
from replay import run,State,grad
import replay
from itertools import product
seeds=['C96','C128','N96','N128'];units=np.array([.3,.3,2*np.pi/np.sqrt(.3),2*np.pi/np.sqrt(.3)])
starts=np.fromfile(F16/'stage-16/shared/states.bin',dtype='<f8').reshape(2,4,4)
def cases():return product('CN','YD',seeds,grids)
def origin(s):return s[0],int(s[1:])*1000
def data(team,arm,s,n):
    if team=='N':
        f=N16/f'data/b_states/b16_{arm}_{s}_fut{n}.npz'
        with load(f)as z:
            assert (str(z['arm']),str(z['arm_name']),str(z['seed']),z['fut_steps'],z['dw10'],z['dw11'])==(arm,arms[arm],s,n,-int(arm=='D'),-1)
            assert not (z['timeout'] or z['total_guards'] or z['guard_reason']) and z['completed_segs']==400 and z['stop_seg']==1900
            assert not z['seg_guards'].any() and not z['seg_reasons'].any() and z['total_steps']==n*400 and z['dense_per_seg']==256
            assert z['seg_steps'].shape==(400,)and (z['seg_steps']==n).all()
            e,y=z['planet_edges'],z['planet_dense']
    else:
        f=C16/f'data/{arm}_{s}_{n}.npz'
        with load(f)as z:
            assert (str(z['arm']),str(z['seed']),z['n'])==(arm,s,n) and z['stop']==1900 and not z['timeout']
            assert z['stats'].shape==(400,3) and (z['stats'][:,0]==n).all()and not z['stats'][:,1].any()
            assert list(z['back'])==[cells[i]for i in range(1500,1900)]
            e,y=z['state'],z['dense']
    assert e.shape==(401,4) and y.shape==(400,256,4)
    assert equal(e[0],starts['YD'.index(arm),seeds.index(s)]) and equal(e[1:],y[:,-1])
    assert np.isfinite(e).all() and np.isfinite(y).all()
    return e,y
def key(k):
    team,arm,s,n=k
    return dict(solver=team,arm=arm,seed=s,n=n)
def ident(k):return '_'.join(map(str,k))
def oldhist(arm,s,obs0):
    side,n=origin(s)
    return load(L/f'old-{side}-{arm}-{n}.npz')[obs0]
def from16():
    # Bind the archived Stage 16 RK8 for these checks using the same ABI as its Stage 15 predecessor.
    z=ct.CDLL(str(L/'n16.so'))
    for new,old in [('run_cont_rk8_s16b','run_cont_rk8_s15b'),('eval_harm_s16b_d','eval_harm_s15b_d'),('probe_ep_double','probe_ep_double')]:
        f=getattr(z,new);g=getattr(nk,old);f.argtypes=g.argtypes;f.restype=g.restype;setattr(z,old,f)
    replay.nk=z
    assert all((C16/'src'/x).read_bytes()==(C/'src'/x).read_bytes() for x in ['stage.c','map.c','table.h'])
