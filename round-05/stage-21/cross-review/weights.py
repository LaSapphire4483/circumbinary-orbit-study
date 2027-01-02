"""Exploratory after both seals. Cross two positive normal weights and two unit tangents on the identical orbit."""
from raw import *
from compare import cutoff
from itertools import product
rows=[];changes=[]
for team,n,j,sign in product('CN',[96000,128000],[1,3],'-+'):
    i=f'j{j}_mS{sign}';_,normal,t,v=get(i);v0=get(i[:2]+'_ref')[-1];alpha=float.fromhex(starts[i].alpha_hex);beta=v0@normal
    tfix=v0-beta*normal;tfix/=norm(tfix)
    assert 0<beta<1
    shift=.5*np.log((1-beta*beta)/(1-alpha*alpha))-np.log(beta/alpha)
    for arm in ('r00','r16','r32'):
        y,m,d=readraw(team,i,n,arm)
        for w in four:
            samples=m[W[w]];values={}
            for mode,u,h in [('primary',t,alpha),('weight',t,beta),('tangent',tfix,alpha),('fixed',tfix,beta)]:
                a=samples@u*np.sqrt(1-h*h);b=samples@normal*h;q=np.log(size(a)/size(b))
                rho=size(a+b)/(size(a)+size(b));G=rms(a+b)
                values[mode]=dict(q=q,rho=rho,G=G)
                rows.append(dict(team=team,n=n,id=i,window=w,arm=arm,mode=mode,normal=h,ratio=h/alpha,rho=rho,q=q,G=G,near=rho<=.02))
            z=values
            assert abs(z['weight']['q']-z['primary']['q']-shift)<1e-11
            for k in ['q','rho','G']:
                h,l,r,f=[z[key][k]for key in ['primary','weight','tangent','fixed']]
                changes.append(dict(team=team,n=n,id=i,window=w,arm=arm,metric=k,weight=l-h,tangent=r-h,interaction=f-l-r+h,full=f-h,residual=f-l))
df=save('posthoc_weights',rows);z=save('posthoc_weight_changes',changes)
a=df[(df.id=='j3_mS-')&df.window.isin(['late','1740'])]
b=a.pivot(index=['team','n','window','mode'],columns='arm',values='rho')
print(b.to_string())
print(z[(z.id=='j3_mS-')&z.window.isin(['late','1740'])&(z.metric=='q')].agg({'weight':['min','max'],'residual':['min','max']}))
for k,h in a.groupby('mode'):
    print(k,h.ratio.iloc[0])
    for var in ['q','rho','G']:
        d=h.pivot(index=['team','window','n'],columns='arm',values=var)
        diff=(d.r32-d.r00).unstack()
        print(var,diff.min().min(),diff.max().max(),{cutoff(*v)for v in diff.values})
