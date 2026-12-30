"""Post hoc restart. Never alter raw/. Store two extra scalar profiles and all sign brackets."""
from solver import *
def run(args):
    j,n=args
    with np.load(f'raw/pair_{j}_{n}.npz')as z:
        p=np.column_stack([oldsamples(j,n,k).reshape(-1,24)for k in (0,1)]+[z['half'].reshape(-1,24),z['split'].reshape(-1,32)])
        common=z['common']
    q=p[2303].copy();pieces=[];D=[]
    for seg in (1729,1730):
        begin=q.copy();rc,out,audit=runseg(j,n,q,grid(seg),seg,n);assert not rc and audit[-1]==n
        assert same(out[n//256-1::n//256],p[(seg-1720)*256:(seg-1719)*256])
        a=[]
        for k in (0,2,1):
            x=out[:,k*24:k*24+24].reshape(n,6,4)
            mv=(x[:,1:5]/units).transpose(0,2,1);d=x[:,5]/units
            u,v=weights(j)
            a.extend([norm(d),norm(mv@u)-norm(mv@v),norm(mv@v0[j]-d)/norm(d)])
            if k==0:assert same(d[n//32000-1::n//32000],common[1+32000*(seg-1729):1+32000*(seg-1728),12:16])
        pieces.append(np.array(a).T)
    first=[]
    for k in (0,2,1):
        v=p[2303,k*24:k*24+24].reshape(6,4)
        M=(v[1:5]/units).T;a,b=weights(j);d=v[5]/units
        first.extend([norm(d),norm(M@a)-norm(M@b),norm(M@v0[j]-d)/norm(d)])
    x=np.vstack([first,*pieces])
    assert len(x)==2*n+1 and np.isfinite(x).all()
    np.savez_compressed(f'supplement/scalars_{j}_{n}.npz',values=x[::n//6400])
    rows=[]
    for r,k in enumerate([0,2,1]):
        g,d,er=x[:,3*r:3*r+3].T;ix=g.argmin()
        idx=np.flatnonzero(d[:-1]*d[1:]<=0)
        rows.append(dict(**meta(j),n=n,model=modes[k],samples=len(g),exact=True,G=g[ix],i=ix,time=1729+ix/n,endpoint=ix in (0,2*n),min_d=min(d),max_d=max(d),min_abs_d=min(abs(d)),
            count=len(idx),bracket_left=' '.join(map(str,idx)),max_rel=max(er),scalar_digest=sha(x[:,3*r:3*r+3].tobytes())))
    return rows
if __name__=='__main__':
    with mp.get_context('fork').Pool(4)as pool:
        result=pool.map(run,product((2,3),grids))
    f=save('supplement/refined',[row for r in result for row in r])
    print(f[['center','n','model','samples','i','G','min_d','count','max_rel']].to_string(index=False))
