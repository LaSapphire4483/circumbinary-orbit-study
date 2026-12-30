"""Post-seal. Recheck radius directly, separate actual sampled r extrema and gain events."""
from timing import *
from common import *
@lru_cache(None)
def back(n):
    result=np.empty((2*n,12));ds=result.reshape(2,n,12)
    for s in [0,1]:
        gr=grid(1729+s);L.anchors(address(gr),n,address(ds[s]))
        ds[s,-1]=anchors[10+s].ravel()
    return np.vstack([anchors[9].ravel(),result]).reshape(-1,3,4)
def phases():
    obs=read('B1_points.csv');rows=[];ev=[];pairs=[];control=[]
    for j,n in product([2,3],grids):
        bg=back(n)
        for team in 'CN':
            y,yn=load20(team,j,n)
            ia,ib=((95,101) if j==2 else (23,29))
            rawids=np.arange(ia*n//100,ib*n//100+1)
            pts=yn[:len(rawids)]if j==3 else yn[-len(rawids):]
            for m,x,idx in [(32000,y,np.arange(2*32000+1)),(n,pts,rawids)]:
                tag=dict(**lab(j,n),team=team,rate=m);b=bg[idx*(n//m)]
                relp=x[:,:4]-b[:,:2].mean(1);r=mag(relp[:,:2])
                lon=np.unwrap(np.arctan2(relp[:,1],relp[:,0]))
                g,d,l,q,la,lb=values(x)
                peri=np.flatnonzero((r[1:-1]<r[:-2])&(r[1:-1]<r[2:]))+1
                apo=np.flatnonzero((r[1:-1]>r[:-2])&(r[1:-1]>r[2:]))+1
                selected=obs[(obs.stage=='B1')&(obs.team==team)&(obs.center==j)&(obs.n==n)&(obs.rate==m)]
                def get(role):
                    i=int(selected[selected.role==role].i.iloc[0]);return i-idx[0]
                a,c,u,v=map(get,('near','peak','main','Q_between'))
                assert (r>0).all()
                # Native window close to a trough can exclude the next apsis. Use entire 32k for context.
                for role in ('left','right','near','peak','main','Q_between'):
                    k=get(role);out=dict(**tag,role=role,i=idx[k],t=1729+idx[k]/m,r=r[k],dr_per_day=(r[k+1]-r[k-1])*m/(2*DAY),
                        G=g[k],weightedA=la[k],weightedB=lb[k],sweep_deg=np.degrees(lon[k]-lon[a]),days_from_near=(k-a)*DAY/m)
                    for xname,inds in [('peri',peri),('apo',apo)]:
                        if len(inds):
                            z=inds[np.argmin(abs(inds-k))]
                            out.update({xname+'_i':idx[z],xname+'_r':r[z],xname+'_days_from_feature':(z-k)*DAY/m})
                    rows.append(out)
                if m==32000:
                    # Test association of radius with gain extrema across the window.
                    p=np.flatnonzero((g[1:-1]<g[:-2])&(g[1:-1]<g[2:]))+1
                    h=np.flatnonzero((g[1:-1]>g[:-2])&(g[1:-1]>g[2:]))+1
                    for k0,o in [('minimum',p),('maximum',h)]:
                        bounds=np.sort(np.r_[peri,apo]);o=o[(o>bounds.min())&(o<bounds.max())]
                        to=lambda ev:np.min(abs(o[:,None]-ev[None,:]),axis=1)
                        da=to(apo);dp=to(peri)
                        control.append(dict(**tag,event=k0,count=len(o),closer_apo=(da<dp).sum(),closer_peri=(dp<da).sum(),median_apo_days=np.median(da)*DAY/m,median_peri_days=np.median(dp)*DAY/m))
                if j==3:
                    pairs.append(dict(**tag,A_change=la[c]/la[a],B_change=lb[c]/lb[a],d_change=d[c]-d[a],
                        Q_ratio=q[a]/q[u],GL_ratio=g[u]/g[a],L_share_peak=l[c]/(l[c]+q[c]),L_share_min=l[u]/(l[u]+q[u]),
                        lag_minQ_days=(u-v)*DAY/m,deltaLongitude=np.degrees(lon[u]-lon[a]),time_diff=(u-a)*DAY/m))
    r=save('posthoc_phase',rows);c=save('posthoc_all_peaks',control);p=save('posthoc_change',pairs)
    print(r[(r.n==128000)&(r.rate==128000)&(r.team=='N')&(r.center==3)][['role','r','dr_per_day','weightedA','weightedB','sweep_deg','peri_r','peri_days_from_feature','apo_r','apo_days_from_feature']].to_string(index=False))
    print(c[(c.team=='N')&(c.n==128000)].to_string(index=False))
    print(p[p.rate==128000].to_string(index=False))
if __name__=='__main__':phases()
