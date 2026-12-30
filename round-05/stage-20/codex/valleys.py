"""B1. Sampled times are integer offsets relative to 1729. No fitting to obtain extrema."""
from integrate20 import *
days=H*365.25
def size(v):return np.linalg.norm(v)
def err(v,w):return size(v-w)/size(w)
def meta20(j,n):return dict(**meta(j),n=n)
def measures(data):
    x,b,v=data[:,4:8],data[:,8:12],data[:,12:16]
    a=norm(x);c=norm(b);d=a-c
    g=norm(v);Q=a*c*norm(x/a[:,None]+b/c[:,None])**2
    return g,d,d*d,Q
def nearest_dist(k,interval):return max(interval[0]-k,0,k-interval[1])
def scan(j,n,tag,step,index,data,num):
    g,d,L,Q=measures(data);e=L+Q
    a,b,v=data[:,4:8],data[:,8:12],data[:,12:16]
    assert np.isfinite(data).all() and np.min(np.c_[norm(a),norm(b),g])>1.e-12
    assert np.max(abs(e/norm(a+b)**2-1))<1.e-7
    l=np.diff(index)==1
    loc=np.flatnonzero(l[:-1]&l[1:]&(g[1:-1]<g[2:])&(g[1:-1]<g[:-2]))+1
    loc=loc[np.argsort(g[loc],kind='stable')]
    br=[(i,i+1) for i in np.flatnonzero(l&(d[1:]*d[:-1]<0))]+[(i,i)for i in np.flatnonzero(d==0)]
    br.sort()
    m=int(g.argmin());base=dict(**meta20(j,n),tag=tag,rate=step)
    for rank,i0 in enumerate(loc,1):
        local.append(dict(**base,rank=rank,i=index[i0],time=1729+index[i0]/step,G=g[i0],d=d[i0],L=L[i0],Q=Q[i0]))
    for x,y in br:
        bracket.append(dict(**base,left=index[x],right=index[y],d_l=d[x],d_r=d[y]))
    cens=not br or m not in loc
    if cens:
        records.append(dict(**base,censored=True,i=index[m],time=1729+index[m]/step,G=g[m],nloc=len(loc),nswitch=len(br)))
        return
    left,right=min(br,key=lambda k:(nearest_dist(index[m],index[list(k)]),index[k[0]]))
    u=min(loc,key=lambda k:(nearest_dist(index[k],(index[left],index[right])),index[k]))
    lo,hi=sorted((u,m));assert l[lo:hi].all()
    peak=lo+int(g[lo:hi+1].argmax())
    qi=lo+int(Q[lo:hi+1].argmin())
    interior=lo<peak<hi and g[peak]>max(g[peak-1],g[peak+1])
    ratio=g[peak]/max(g[u],g[m]);dt=days/step
    def epoch(i):return 1729+index[i]/step
    gl=g.argmin();lm=L.argmin();qm=Q.argmin();t0=e.argmin()
    for label,k in [('left',left),('right',right),('closest',u),('minimum',m),('peak',peak),('minL',lm),('minQ',qm),('minSum',t0),('minQbetween',qi)]:
        zz=dict(**base,role=label,i=index[k],time=epoch(k),G=g[k],d=d[k],L=L[k],Q=Q[k],Lfrac=L[k]/e[k],sumSq=e[k],G2=g[k]**2,
            deltaL=L[k]-L[u],deltaQ=Q[k]-Q[u],deltaSum=e[k]-e[u],errG=abs(e[k]-g[k]**2),dcol=data[k,16])
        if 0<k<len(g)-1 and l[k-1] and l[k]:
            zz.update(i_left=index[k-1],i_right=index[k+1],G_left=g[k-1],G_right=g[k+1])
            for lab,vv in [('L',L),('Q',Q),('G2',g*g)]:
                zz[lab+'_left']=(vv[k]-vv[k-1])/dt;zz[lab+'_right']=(vv[k+1]-vv[k])/dt
                zz[lab+'_central']=(vv[k+1]-vv[k-1])/(2*dt)
        points.append(zz)
    i2=[k for k in loc if k!=m];far=[k for k in i2 if abs(index[k]-index[m])*50>=step]
    lag0=(index[m]-index[right])*dt;lag1=(index[m]-index[left])*dt
    records.append(dict(**base,censored=False,i=index[m],time=epoch(m),G=g[m],nloc=len(loc),nswitch=len(br),
        left=epoch(left),right=epoch(right),lag_min=lag0,lag_max=lag1,lag_mid=(lag0+lag1)*.5,lag_lo=lag0-dt,lag_hi=lag1+dt,
        nearest=epoch(u),near_G=g[u],near_rank=list(loc).index(u)+1,near_L=L[u],near_Q=Q[u],
        time_peak=epoch(peak),peak_G=g[peak],peak_ratio=ratio,separated=interior and ratio>=1.01,
        second=epoch(i2[0])if i2 else np.nan,separated_second=epoch(far[0])if far else np.nan,
        time_L=epoch(lm),time_Q=epoch(qm),time_Qbetween=epoch(qi),time_S=epoch(t0),L=L[m],Q=Q[m],Lfrac=L[m]/e[m],
        dL=L[m]-L[u],dQ=Q[m]-Q[u],dG2=g[m]**2-g[u]**2,Qgap_in_32k=(index[m]-index[qi])*32000/step,
        sumrel=np.max(abs(e/g**2-1)),colrel=np.max(data[:,16]/g),colabs=np.max(data[:,16]),consistency=num))
def ready():
    subprocess.run(['sha256sum','--quiet','-c','raw.sha256'],check=True)
    assert len(list(Path('raw').glob('*.npz')))==8
def mains():
    ready()
    for j in (2,3):
        a={}
        for n in grids:
            with np.load(f'raw/pair_{j}_{n}.npz')as z:
                assert z['exact'].all() and not z['rc']
                a[n]=z['common'];b=z['native']
                assert a[n].shape==(64001,17)
                for step in [n,32000]:
                    index=np.hstack([np.arange(l*step//1000,r*step//1000+1)for l,r in windows])
                    if step==n:
                        native=index
                        assert len(b)==len(index)
                    else:
                        take=np.searchsorted(native,index*(n//step))
                        assert same(a[n][index],b[take])
        v,w=[a[n][:,12:16] for n in grids]
        choose=[np.argmin(norm(v)),np.argmin(norm(w))]
        gc=norm(v-w)/norm(w)
        match=dict(center=j,max_vec_rel=gc.max(),max_vec_abs=norm(v-w).max(),gap=abs(choose[0]-choose[1]),
            depth=abs(min(norm(v))/min(norm(w))-1),grid_worst_i=gc.argmax())
        matched.append(match)
        for n in grids:
            with np.load(f'raw/pair_{j}_{n}.npz')as z:
                for rate in (64,256,1280,6400,32000):
                    scan(j,n,'common',rate,np.arange(2*rate+1),a[n][::32000//rate],gc.max())
                idx=np.hstack([np.arange(l*n//1000,r*n//1000+1)for l,r in windows])
                scan(j,n,'native',n,idx,z['native'],gc.max())
    f=save('timing',records);save('features',points);save('local_minima',local);save('equal_length',bracket);save('trough_grids',matched)
    r=f[f.rate>=32000]
    print(r[['center','rate','lag_min','lag_max','near_rank','peak_ratio','Lfrac','dL','dQ','Qgap_in_32k','colrel']].to_string(index=False))
    print(matched)
    print('max mismatch squared',r.sumrel.max())
if __name__=='__main__':
    local=[];bracket=[];records=[];points=[];matched=[]
    mains()
