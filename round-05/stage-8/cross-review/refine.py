from pathlib import Path
import os,sys
dest=Path(__file__).resolve().parent
os.chdir(dest.parent/'codex');sys.path.insert(0,'src')
from core import *
weights={1:[.8125,.875,.9375,1],6:[.125,.1875,.25,1],9:[.125,.1875,.25,1]}
def rescore():
    result=[]
    for ph,v in weights.items():
        for n in [32000,64000]:
            f=dest/'runs'/f'p{ph}_{n}.npz'
            new=np.load(f);old=np.load(f'part2/p{ph}_{n}.npz')
            rows=score(f)
            assert np.array_equal(new['states'][:,:3],old['states'][:,:3])
            for j,r in enumerate(rows):
                w=v[j];assert w==r['w11']
                repeat=(w*8)%1==0
                if repeat:
                    pos=int(w*8)
                    assert new['last'][j]==old['last'][pos]
                    k=int(new['last'][j])-1229
                    assert np.array_equal(new['states'][:k,3+j],old['states'][:k,3+pos])
                for mode in ('raw','smooth'):
                    cut=min(r['cut'],rows[-1]['cut'])-(H*.5 if mode=='smooth' else 0)
                    kind,dt=contrast(rows[-1][mode],r[mode],cut)
                    r[mode+'_kind']=kind;r[mode+'_delay']=dt
                result.append(dict(**r,repeat=repeat))
    z=pd.DataFrame(result);z.to_csv(dest/'refined.csv',index=False)
    print(z[['phase','n','w11','edge','raw_kind','raw_delay','smooth_delay','fail','stop','repeat']].round(2).to_string(index=False))
if __name__=='__main__':
    if '--run' in sys.argv:
        start=time.monotonic()
        (dest/'runs').mkdir(exist_ok=True)
        jobs=[(p,1230,1500,n,4,[[0,1-w,0,20]for w in weights[p]],dest/'runs'/f'p{p}_{n}.npz',start+235)for n in [64000,32000] for p in [1,6,9]]
        with get_context('fork').Pool(4)as pool:pool.map(integrate,jobs,chunksize=1)
    rescore()
