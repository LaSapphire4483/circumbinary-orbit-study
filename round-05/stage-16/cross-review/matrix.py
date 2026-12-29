"""Each entry is a pointwise paired contrast on the intersection of the two supports."""
from common import *
limits=(1,5,10,30,90)
def summary(item,t,z,angle=True):
    i=np.argmax(abs(z))
    result=dict(**item,first=t[0],cut=t[-1],init_val=abs(z[0]),init_signed=z[0],end_val=abs(z[-1]),end_signed=z[-1],
              peak_val=abs(z[i]),peak_signed=z[i],peak_at=t[i],rms_val=np.sqrt(np.mean(z*z)))
    if angle:
        for h in limits:
            hits=np.flatnonzero(abs(z)>h)
            result['over_'+str(h)]=t[hits[0]] if hits.size else -1.
    return result
def pair(i,t,z,table,windows,angle=True):
    table.append(summary(i,t,z,angle))
    for k in (1500,1600,1700,1800):
        cut=(t>=k)&(t<=k+100)
        windows.append(summary(dict(**i,window=f'{k}-{k+100}'),t[cut],z[cut],angle))
def dist(x):return np.linalg.norm(x/units,axis=1)
def analyze():
    results=[];windows=[];swaps=[];origin=[];diags=[];trace=[];interaction=[];dsplit=[]
    for arm in 'YD':
        v={}
        for team,s,n in product('CN',seeds,grids):
            k=(team,arm,s,n)
            with load(L/f'R-{ident(k)}.npz')as a:v[team,s,n]={j:a[j] for j in ['x','canonical','velocity','canonical_edge','velocity_edge']}
        for rate,label in [(1,'1_edge'),(64,'64_dense'),(256,'256_dense')]:
            t=1500+np.arange(400*rate+1)/rate
            for tag in ('canonical','velocity','norm_state_dist'):
                ang=tag!='norm_state_dist'
                def vec(team,s,n):
                    w=v[team,s,n]
                    if not ang:return w['x'][::256//rate]
                    return w[tag+'_edge'] if rate==1 else w[tag][::256//rate]
                def norm(z):return z if ang else dist(z)
                item=dict(arm=arm,rate=label,obs=tag)
                for team,src in product('CN','CN'):
                    fixed=dict(**item,solver=team,origin=src)
                    a,b,c,d=[vec(team,src+ng,n)for ng in ('96','128')for n in grids]
                    changes={'b-a':b-a,'d-c':d-c,'c-a':c-a,'d-b':d-b,'d-a':d-a,
                             'I=d-c-b+a':(d-c)-(b-a)}
                    assert np.max(abs((b-a)+(d-b)-(d-a)))<1e-10 and np.max(abs((c-a)+(d-c)-(d-a)))<1e-10
                    for name,z in changes.items():
                        if not ang and name.startswith('I='):continue
                        pair(dict(**fixed,contrast=name),t,norm(z),results,windows,ang)
                    if ang:
                        for path,e,f in [('grid_first',b-a,d-b),('start_first',c-a,d-c)]:
                            tot=abs(e)+abs(f);net=d-a;I=(d-c)-(b-a)
                            for lab,i in [('peak_diagonal',abs(net).argmax()),('peak_interaction',abs(I).argmax()),('max_components',tot.argmax()),('end',len(t)-1)]:
                                diags.append(dict(**fixed,path=path,at=lab,t=t[i],first=e[i],second=f[i],sum=net[i],
                                    I=I[i],cancel=1-abs(net[i])/tot[i] if tot[i]>0 else 0))
                        if rate==1:
                            for j in range(len(t)):interaction.append(dict(**fixed,t=t[j],a=a[j],b=b[j],c=c[j],d=d[j],
                                future96=b[j]-a[j],future128=d[j]-c[j],seed96=c[j]-a[j],seed128=d[j]-b[j],
                                I=I[j],diagonal=d[j]-a[j]))
                for team,src,n in product('CN',grids,grids):
                    diff=norm(vec(team,'N'+str(src//1000),n)-vec(team,'C'+str(src//1000),n))
                    pair(dict(**item,solver=team,hist_steps=src,fut_steps=n,contrast='source'),t,diff,origin,windows,ang)
                for s,n in product(seeds,grids):
                    x=vec('N',s,n);y=vec('C',s,n)
                    assert np.max(abs(x[0]-y[0]))==0
                    diff=norm(x-y)
                    pair(dict(**item,seed=s,n=n,contrast='solver'),t,diff,swaps,windows,ang)
                    if ang:
                        diff0=diff
                        diff1=vec('N',s,128000)-vec('C',s,128000)
                        diff2=vec('N',s,96000)-vec('C',s,96000)
                        if n==96000:
                            dsplit.append(summary(dict(**item,seed=s),t,diff1-diff2))
                    if rate==1 and tag=='canonical':
                        for j in range(len(t)):
                            trace.append(dict(arm=arm,seed=s,n=n,t=t[j],C=y[j],N=x[j],gap=diff[j]))
    for k,w in [('terms',results),('windows',windows),('programs',swaps),('origins',origin),('paths',diags),('signed',interaction),('traces',trace),('solver_grid_interaction',dsplit)]:
        print(k,len(w));write(k,w)
    f=pd.DataFrame(swaps)
    print(f.groupby(['arm','obs','rate']).peak_val.max().unstack())
if __name__=='__main__':analyze()
