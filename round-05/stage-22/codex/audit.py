"""After scoring. Re-evaluate primary roots at both grids from the original four-vector arrays."""
from controls import *
from scipy.optimize import brentq
raw=jobs22();data=read('boundaries.csv')
bounds=data.loc[data.window.isin(['1740','late'])]
audit=[];bars=[];swaps=[]
for key,p in spec.items():
    a,b=ab(key);x=a/np.sqrt(1-a*a)
    for k in [96000,128000]:
        mats=[records(raw[key,j,k])[1]for j in (0,1)]
        for w in ['1740','late']:
            for mode,nr in [('T',2),('J',3)]:
                aa=[v[windows[w]].astype(np.longdouble)for v in mats]
                tan=point(key)[nr];nor=point(key)[1]
                u=[rms(M@tan)for M in aa];v=[rms(M@nor)for M in aa]
                def calc(ss,what):
                    y=x*ss;arg=tan.astype(np.longdouble)+y*nor.astype(np.longdouble)
                    L,H=[rms(M@arg)for M in aa]
                    A=L/(u[0]+y*v[0]);B=H/(u[1]+y*v[1])
                    return float({'gain':(H-L)/(H+L),'rho':B-A,'band0':A-.02,'band1':B-.02}[what])
                for q in bounds[(bounds.id==key)&(bounds.window==w)&(bounds['mode']==mode)].itertuples():
                    pts=[z for z in ([q.s1,q.s2]if k==128000 else [q.s1_96,q.s2_96])if np.isfinite(z)]
                    pieces=[.5]+pts+[1.5]
                    mids=[(l+r)*.5 for l,r in zip(pieces,pieces[1:])]
                    signlist=','.join(str(int(np.sign(calc(f,q.metric))))for f in mids)
                    assert signlist==q.signs
                    for j,t0 in enumerate(pts):
                        root=brentq(calc,mids[j],mids[j+1],args=(q.metric,),xtol=2e-14)
                        audit.append(dict(id=key,window=w,mode=mode,metric=q.metric,n=k,s=t0,root=root,error=abs(root-t0),residual=abs(calc(t0,q.metric))))
                    if len(pts)==2 and q.metric=='gain':
                        bars.append(dict(id=key,window=w,mode=mode,n=k,lo=pts[0],hi=pts[1],width=pts[1]-pts[0],in_grid=bool(q.mesh_ok),mid=calc(mids[1],'gain')))
a=save('root_substitution',audit);v=save('two_roots',bars)
assert a.residual.max()<1e-8 and a.error.max()<1e-7
print('Independent full-vector post-check',len(a),a.error.max(),a.residual.max())
print(v[~v.in_grid].to_string(index=False))
f=read('flags.csv')
for (key,w,arm),gg in f.groupby(['id','window','remove']):
    s=gg.set_index('mode')
    swaps.append(dict(id=key,window=w,remove=arm,valid=s.valid.all(),T=int(s.loc['T'].side),F=int(s.loc['F'].side),flip=s.loc['T'].side*s.loc['F'].side<0))
g=save('threshold_swaps',swaps);print('Swaps',g[g.window.isin(['1740','late'])].groupby(['window']).flip.sum())
