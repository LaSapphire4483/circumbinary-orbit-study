"""Dimensionless residual and gain boundaries. Direct mesh checks use the original two-vector Gram geometry."""
from controls import *
from scipy.optimize import brentq
import math
def odds(h):return h/math.sqrt((1-h)*(1+h))
def poly(co):
    z=max(map(abs,co))
    if z<=1e-28:return [],'equal'
    a,b,c=(x/z for x in co)
    if abs(a)<1e-14:
        if abs(b)<1e-14:return [],'constant'
        return [-c/b],'linear'
    d=b*b-4*a*c
    if d< -1e-13:return [],'none'
    if abs(d)<=1e-13:return [-b/(2*a)],'tangent'
    q=-.5*(b+math.copysign(math.sqrt(d),b))
    return sorted([q/a,c/q]),'quadratic'
def curve(l,r,x,metric):
    m=[k.U/(x*k.V) for k in (l,r)]
    e=[k.eta for k in (l,r)]
    def check(s):
        # Numerically form the components along and perpendicular to M n
        def val(k):
            u=k.U;v=k.V*x*s
            c=2*k.eta*k.eta-1
            p=u*2*k.eta*np.sqrt(max(0.,1-k.eta*k.eta))
            L=np.hypot(p,c*u+v)
            return L/(u+v),L/np.hypot(1,x*s)
        R,G=val(l);S,H=val(r)
        return {'rho':S-R,'gain':(H-G)/(G+H),'band0':R-.02,'band1':S-.02}[metric]
    if metric=='rho':
        k,h=[math.sqrt(max(0.,(1-eta*eta)*a))for a,eta in zip(m,e)]
        co=[0.,h-k,h*m[0]-k*m[1]]
    elif metric=='gain':
        w=max(l.U,r.U,l.V*x,r.V*x)
        def p(k,t):return np.array([(k.V*x/w)**2,(4*k.eta**2-2)*(k.U/w)*(k.V*x/w),(k.U/w)**2])
        co=p(r,1)-p(l,0)
    else:
        k=int(metric[-1]);a=m[k];h=e[k];delta=.02**2
        co=[1-delta,(4*h*h-2-2*delta)*a,(1-delta)*a*a]
    roots,kind=poly(co)
    if metric in ['rho','gain'] and max(map(abs,co))<1e-13:kind='degenerate'
    roots=[a for a in roots if .5-1e-12<=a<=1.5+1e-12]
    if any(min(abs(z-.5),abs(z-1.5))<1e-9 for z in roots):kind='endpoint'
    grid=np.linspace(.5,1.5,401);y=check(grid)
    hits=[brentq(check,grid[j],grid[j+1],xtol=1e-14) for j in np.flatnonzero(y[1:]*y[:-1]<0)]
    for j in np.flatnonzero(y==0):hits.append(grid[j])
    hits.sort()
    if kind in ['equal','degenerate']:roots=[];hits=[]
    error=max([abs(check(b))for b in roots]+[0])
    mesh=len(roots)==len(hits)and all(abs(z-b)<1e-7 for z,b in zip(roots,hits))
    # Keep a coarse-grid miss visible. A quadratic can change sign twice in one cell.
    # Independently check each bracket by splitting at the quadratic vertex.
    more=list(grid)
    if abs(co[0])>1.e-18:
        vertex=-co[1]/(2*co[0])
        if .5<vertex<1.5:more.append(vertex)
    more=np.unique(more);a=check(more)
    refined=[brentq(check,more[j],more[j+1],xtol=1e-14) for j in np.flatnonzero(a[1:]*a[:-1]<0)]
    refined.extend(more[j]for j in np.flatnonzero(a==0))
    if kind in ['equal','degenerate']:refined=[]
    brackets=len(roots)==len(refined) and all(abs(z-w)<1e-7 for z,w in zip(roots,sorted(refined)))
    return check,roots,kind,error,mesh,brackets
def solve():
    data=read('observations.csv');out=[];proof=[]
    for (key,w,mode),group in data.query('mode in ["T","J"]').groupby(['id','window','mode']):
        a,b=ab(key);x=odds(a);beta=odds(b)/x
        if len(group)!=4:continue
        tab=group.set_index(['n','remove'])
        for metric in ['rho','gain','band0','band1']:
            rec=[curve(tab.loc[g,0],tab.loc[g,1],x,metric)for g in (96000,128000)]
            (lo,p,u,e,m,ml),(hi,q,v,f,k,kl)=rec
            match=len(p)==len(q)
            drift=max([abs(a-b)for a,b in zip(p,q)]+[0]) if match else np.nan
            ok=match and drift<=.001 and max(e,f)<1e-8 and ml and kl and all(x0 not in ('tangent','endpoint','equal','degenerate')for x0 in (u,v))
            ok=bool(ok and group.col.max()<=.01 and group.grid.max()<=.1)
            edges=[.5]+q+[1.5];mids=[(i+j)/2 for i,j in zip(edges,edges[1:])]
            sg=[sig(lo(j),hi(j))for j in mids]
            ok=ok and 0 not in sg and all(a*b<0 for a,b in zip(sg,sg[1:]))
            sgstr=','.join(map(str,sg))
            get=lambda l,i:l[i]if len(l)>i else np.nan
            out.append(dict(id=key,center=spec[key]['center'],i=spec[key]['tick'],window=w,mode=mode,metric=metric,s_beta=beta,kind96=u,kind128=v,nroots96=len(p),nroots=len(q),s1=get(q,0),s2=get(q,1),s1_96=get(p,0),s2_96=get(p,1),max_drift=drift,residual=max(e,f),mesh_ok=m and k,bracket_ok=ml and kl,signs=sgstr,base=hi(1.),fixed=hi(beta),sbase=sig(lo(1.),hi(1.)),sfixed=sig(lo(beta),hi(beta)),resolved=ok))
    c=save('boundaries',out)
    a=c[c.window.isin(['late','1740'])& (c.i.astype(int).abs().between(1,3))]
    print('all',len(c),'mesh mismatch',sum(~c.mesh_ok),'primary held-out')
    print(a.groupby(['center','window','mode','metric','nroots','resolved']).size().to_string())
    print('maximal root residual',a.residual.max(),'maximal drift',a.max_drift.max())
if __name__=='__main__':solve()
