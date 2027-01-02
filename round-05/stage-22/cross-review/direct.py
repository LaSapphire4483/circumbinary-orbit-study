"""Review-only substitute into raw four-vector products; independent of the archived root solvers."""
from paired import *
from scipy.optimize import brentq
def verify(db):
    results=[]
    for side in ['C','N']:
        table=read(WD/side/'boundaries.csv')
        for (tag,window,mode),block in table[table.window.isin(['1740','late','1730','full'])].groupby(['id','window','mode']):
            alpha,beta=ab(tag); x0=alpha/np.sqrt(1-alpha**2); tangent=point(tag)[2 if mode=='T' else 3]; normal=point(tag)[1]
            for n in [96000,128000]:
                M=np.stack([db[side][tag,arm,n][1][windows[window]]for arm in (0,1)]).astype(np.longdouble)
                A=(M@tangent).reshape(2,-1);B=x0*(M@normal).reshape(2,-1)
                norm2=lambda x:np.sqrt(np.sum(x*x,axis=1))
                La,Lb=norm2(A),norm2(B)
                def evalpair(s,metric):
                    g=norm2(A+s*B);r=g/(La+s*Lb)
                    return float({'rho':r[1]-r[0],'gain':(g[1]-g[0])/(g[1]+g[0]),'band0':r[0]-.02,'band1':r[1]-.02}[metric])
                for r in block.itertuples():
                    assert r.resolved,(r.id,r.mode,r.window,r.metric)
                    a=[r.s1,r.s2] if n==128000 else [r.s1_96,r.s2_96]
                    bounds=[.5]+[x for x in a if np.isfinite(x)]+[1.5]
                    mid=[(l+h)/2 for l,h in zip(bounds,bounds[1:])]
                    for idx,s in enumerate(bounds[1:-1]):
                        check=brentq(evalpair,mid[idx],mid[idx+1],args=(r.metric,),xtol=5e-15)
                        results.append(dict(team=side,id=tag,window=window,mode=mode,n=n,metric=r.metric,index=idx+1,s=s,brent=check,error=abs(check-s),residual=abs(evalpair(s,r.metric))))
    x=save('B_direct_substitution',results)
    print(x.groupby(['team',x.window.isin(['1740','late'])]).agg({'s':'size','residual':'max','error':'max'}))
