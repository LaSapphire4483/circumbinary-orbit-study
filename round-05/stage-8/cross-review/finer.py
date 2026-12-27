from refine import *
if __name__=='__main__':
    n=128000;start=time.monotonic()
    jobs=[(p,1230,1500,n,4,[[0,1-w,0,20] for w in weights[p]],dest/'runs'/f'p{p}_{n}.npz',start+175) for p in (1,6,9)]
    if '--run'in sys.argv:
        with get_context('fork').Pool(3)as pool:pool.map(integrate,jobs,chunksize=1)
    out=[]
    for p,_,_,_,_,_,f,_ in jobs:
        new=np.load(f);old=np.load(f'check/p{p}.npz')
        rows=score(f)
        assert np.array_equal(new['states'][:,:3],old['states'][:,:3])
        for j,r in enumerate(rows):
            same=np.flatnonzero(np.all(new['spec'][j]==old['spec'],axis=1))
            if len(same):
                i=int(same[0]);end=int(new['last'][j])-1229
                assert np.array_equal(new['states'][:end,j+3],old['states'][:end,i+3])
            for m in ('raw','smooth'):
                kind,val=contrast(rows[-1][m],r[m],min(r['cut'],rows[-1]['cut'])-(H/2 if m=='smooth' else 0))
                r[m+'_kind']=kind;r[m+'_delay']=val
            out.append(dict(**r,repeat=bool(len(same))))
    a=pd.DataFrame(out);a.to_csv(dest/'finer.csv',index=False)
    print(a[['phase','w11','edge','raw_kind','raw_delay','smooth_delay','fail','repeat']].to_string(index=False))
