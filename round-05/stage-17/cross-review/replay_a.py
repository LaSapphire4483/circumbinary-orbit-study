"""Limited to the registered Stage 16 P5 restart. Checks the Neon's frozen Stage 17 A kernel and the original Codex numerical step."""
from common import *
from multiprocessing import get_context
na=ct.CDLL(str(L/'na.so')).run_cont_rk8_s17a
na.argtypes=[ct.c_char_p,p,ii,ii,ii,dd,dd]+[p]*8;na.restype=ii
def work(k):
    arm,n,sz,j,team=k
    if j==4:ref=old16(team,arm,'C128',n)[0][:21]
    else:
        z=(N17/f'data/a3_rk8_states/a3_neon_rk8_pair_{arm}_{n}_{sz}.npz')if team=='N'else(B16/f'codex/supplement/pair_{arm}_{n}_{sz}.npz')
        with load(z)as u:ref=u['edges'][:,j].copy()
    if team=='N':
        y=np.empty_like(ref);state=ref[0].copy();outs=[np.zeros(n0,dtype=t) for n0,t in [(20,'i8'),(20,'i4'),(20,'i8'),(1,'i4'),(1,'i8'),(1,'i4'),(1,'i8')]]
        code=na(os.fsencode(CACHE15),addr(state),1500,20,n,-int(arm=='D'),-1.,*map(addr,[y]+outs))
        assert not code and [int(x[0])for x in outs[3:]]==[20,0,0,n*20] and not outs[0].any() and not outs[1].any()
    else:y,_=run('C',arm,n,1500,20,1,ref[0])
    return dict(solver=team,arm=arm,n=n,power=sz,lane=j,bitwise=equal(y,ref),max_abs=abs(y-ref).max(),steps=n*20)
if __name__=='__main__':
    jobs=list(product('YD',grids,[7,8],range(4),'NC'))+[(a,n,0,4,s)for a,n,s in product('YD',grids,'NC')]
    with get_context('fork').Pool(4)as pool:res=pool.map(work,jobs,chunksize=1)
    print(write('A_replays',res).groupby('solver').agg({'bitwise':['sum','size'],'max_abs':'max'}))
