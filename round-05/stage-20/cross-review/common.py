from engine import *
import io,subprocess as sp,math
from functools import lru_cache
env=os.environ
N,P,U19,V18,W=[Path(env[k])for k in ('N','P','U','V','W')]
rev=env['N0']
FN='round-05/stage-20/neon/'
default=pd.read_csv(SH/'centers.csv')
tags20=['L0','L05','L1','twopath']
grids=[96000,128000];DAY=H*365.25
def getfile(j,n,k):
    name=f"{tags20[k]}_{seed(j)}_{meta(j)['source']}_{n}"
    fn='data/'+('states' if k!=3 else 'twopath')+'/'+name+'.npz'
    b=sp.check_output(['git','-C',str(R),'show',rev+':'+FN+fn])
    with np.load(io.BytesIO(b),allow_pickle=False)as z:
        assert name==str(z['job_id']) and int(z['center'])==j and int(z['steps_per_seg'])==n
        assert int(z['completed_segs'])==20 and int(z['total_steps'])==20*n and not int(z['total_guards']) and not int(z['guard_reason'])
        return {key:z[key]for key in z.files}
def coeff(j,mode='C'):
    r=(default if mode=='N' else centres).iloc[j];a=float(r.alpha)
    return vec(r,'t'),vec(r,'n'),a,math.sqrt(1-a*a)
def mag(x):return np.linalg.norm(x,axis=-1)
def size(x):return np.linalg.norm(x.ravel())
def rel(x,y):return size(x-y)/max(size(y),1.e-300)
def lab(j,n):return dict(**meta(j),n=n)
def ab(M,j,mode='C'):
    v,w,a,b=coeff(j,mode);return (M@v)*b,(M@w)*a
def bits(x,y):return int(np.count_nonzero(x.view('u8')!=y.view('u8')))
def N19(j,n,k=0):
    key=['Y','none','Yminus10'][k]
    return U19/'neon/data/states'/f"{key}_{seed(j)}_{meta(j)['source']}_{n}.npz"
def C19(j,n,k=0):
    return U19/'codex/raw'/f"{['Y','none','Yminus10'][k]}_{j}_{n}.npz"
def keyold(x):
    return (x[:,0],(x[:,1:5]/units).transpose(0,2,1),x[:,5]/units)
def sz(tag):return read(N/'data'/f'{tag}.csv')
def fix(tag):return read(N/'corrections'/f'{tag}.csv')
