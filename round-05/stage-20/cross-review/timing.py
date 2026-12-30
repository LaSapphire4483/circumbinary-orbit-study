"""Timing rescore from the arrays. Closed windows and integer indices throughout."""
from common import *
def x19(team,j,n):
    if team=='C':
        with np.load(C19(j,n))as z:
            r=np.concatenate([z['samples'][8,-1:],z['extra'].reshape(-1,6,4)])
            assert same(r[25::25],z['samples'][9:11].reshape(-1,6,4))
            assert same(z['initial'][0],base[j])
        return keyold(r)
    with np.load(N19(j,n))as z:
        raw=[]
        assert same(z['y_edges'][0],base[j])
        for name in ('y','M','xi'):
            a=z[name+'_fine'];b=z[name+'_dense'];assert same(a[:,24::25],b[9:11])
            raw.append(np.concatenate([b[8,-1:],a.reshape(-1,*a.shape[2:])]))
    return raw
def pack19(team,j,n,mode='C'):
    y,M,D=x19(team,j,n);a,b=ab(M,j,mode);return np.column_stack([y,a,b,D])
def load20(team,j,n):
    if team=='C':
        with np.load(P/f'raw/pair_{j}_{n}.npz')as z:
            return z['common'][:,:16],z['native'][:,:16]
    z=getfile(j,n,0)
    v=[]
    for l,r,k in [(23,29,'win1'),(95,101,'win2')]:
        assert z[k+'_start_step']==l*n//100 and z[k+'_end_step']==r*n//100
        v.append(z[k+'_yABD'])
    return z['fine32k_yABD'],np.vstack(v)
def values(x):
    y,a,b,v=np.split(x,4,axis=1)
    la=mag(a);lb=mag(b);d=la-lb;L=d*d;Q=la*lb*mag(a/la[:,None]+b/lb[:,None])**2
    return mag(v),d,L,Q,la,lb
def examine(key,idx,x):
    rate=key['rate'];g,d,l,q,aa,bb=values(x);assert len(idx)==len(x)
    connected=np.diff(idx)==1
    loc=np.flatnonzero(connected[1:]&connected[:-1]&(g[:-2]>g[1:-1])&(g[1:-1]<g[2:]))+1
    loc=loc[np.argsort(g[loc],kind='stable')]
    swaps=[(i,i+1)for i in np.flatnonzero(connected&(d[1:]*d[:-1]<0))]+[(i,i)for i in np.flatnonzero(d==0)]
    m=int(g.argmin());assert m in loc and len(swaps)>=1
    left,right=min(swaps,key=lambda b:(max(idx[b[0]]-idx[m],idx[m]-idx[b[1]],0),idx[b[0]]))
    near=min(loc,key=lambda i:(max(idx[left]-idx[i],idx[i]-idx[right],0),i))
    lo,hi=sorted([m,near]);assert connected[lo:hi].all()
    pk=lo+g[lo:hi+1].argmax();ql=lo+q[lo:hi+1].argmin()
    second=loc[1];far=next(i for i in loc[1:] if abs(idx[i]-idx[m])*50>=rate)
    strict=lo<pk<hi and g[pk]>max(g[pk-1],g[pk+1])
    dt=DAY/rate; ll=(idx[m]-idx[right])*dt;hh=(idx[m]-idx[left])*dt
    E=mag(x[:,4:8]+x[:,8:12])**2
    out=dict(**key,i=idx[m],epoch=1729+idx[m]/rate,G=g[m],prev=g[m-1],next=g[m+1],censored=False,
            local_count=len(loc),second=idx[second],secondG=g[second],far=idx[far],farG=g[far],
            crossings=len(swaps),left=idx[left],right=idx[right],tleft=1729+idx[left]/rate,tright=1729+idx[right]/rate,
            lo=ll,hi=hh,lower=ll-dt,upper=hh+dt,near=idx[near],nearG=g[near],delay_from_near=(idx[m]-idx[near])*dt,
            near_delay=((idx[near]-idx[left])+(idx[near]-idx[right]))*dt/2,peak=idx[pk],peakG=g[pk],
            peak_factor=g[pk]/max(g[m],g[near]),strict=bool(strict),separated=bool(strict and g[pk]>=1.01*max(g[m],g[near])),
            L_min_i=idx[l.argmin()],Q_min_i=idx[q.argmin()],Q_between_i=idx[ql],Q_lead=(idx[m]-idx[ql])*dt,net_min_i=idx[E.argmin()],
            deltaL=l[m]-l[near],deltaQ=q[m]-q[near],deltaG2=g[m]**2-g[near]**2,share=l[m]/E[m],same_min=m==near,
            max_id=abs(E-(l+q)).max(),max_sum_direct=abs(E-g*g).max(),col_max=(mag(x[:,4:8]+x[:,8:12]-x[:,12:16])/g).max())
    for role,k in [('left',left),('right',right),('near',near),('main',m),('peak',pk),('Q_between',ql),('L_low',l.argmin()),('Q_low',q.argmin())]:
        a=dict(**key,role=role,i=idx[k],t=1729+idx[k]/rate,G=g[k],A=aa[k],B=bb[k],d=d[k],L=l[k],Q=q[k],Lshare=l[k]/E[k],g2=g[k]*g[k],total=E[k])
        if 0<k<len(idx)-1 and connected[k-1] and connected[k]:
            a.update(prev=g[k-1],next=g[k+1])
            for var,x0 in [('L',l),('Q',q),('G2',g*g)]:
                a[var+'_left_per_day']=(x0[k]-x0[k-1])/dt;a[var+'_right_per_day']=(x0[k+1]-x0[k])/dt
                a[var+'_central_per_day']=(x0[k+1]-x0[k-1])/(2*dt)
        obs.append(a)
    return out,idx[loc],[(idx[i],idx[k])for i,k in swaps]
def main():
    a=sz('a1_trough_cadences_rescore');b=sz('a1_all_local_minima');br=sz('a1_all_equal_length_brackets')
    f=sz('b1_trough_formation');tc=read(P/'timing.csv')
    old=[];fine=[];matching=[];data={};mins=[]
    for j,n in product([2,3],grids):
        for team in 'CN':
            tag=dict(team=team,**lab(j,n));x=pack19(team,j,n)
            for m in (64,256,1280,6400):
                key=dict(**tag,stage='A',rate=m)
                row,loc,sw=examine(key,np.arange(2*m+1),x[::6400//m])
                sel=lambda df:df[(df.team==team)&(df.center==j)&(df.n==n)&(df.cadence==m)]
                r=sel(a).iloc[0]
                assert (r.k_min,r.k_sec_all,r.k_sec_sep002,r.n_local_minima)==(row['i'],row['second'],row['far'],row['local_count'])
                assert sorted(loc)==sorted(sel(b).k) and sw==list(zip(sel(br).k_L,sel(br).k_R))
                row['abs_dG']=abs(r.G_min-row['G'])
                assert row['abs_dG']<1.e-15 and r.censored=='none'
                old.append(row)
            common,native=load20(team,j,n)
            ids=np.r_[23*n//100:29*n//100+1,95*n//100:101*n//100+1]
            take=ids%(n//32000)==0;assert same(native[take],common[ids[take]//(n//32000)])
            assert same(common[::5,:4],x[:,:4]) and same(common[::5,12:],x[:,12:])
            for m,v,ix in [(32000,common,np.arange(64001)),(n,native,ids)]:
                key=dict(**tag,stage='B1',rate=m);row,loc,sw=examine(key,ix,v)
                assert len(sw)==1
                for z,i in enumerate(loc):
                    mins.append(dict(**tag,rate=m,rank=z+1,i=i,G=mag(v[np.searchsorted(ix,i),12:])))
                if team=='N':
                    t=f[(f.provider==tag['source'])&(f.n==n)&(f.steps_per_seg_grid==m)].iloc[0]
                    assert (row['i'],row['left'],row['right'],row['near'])==(t.k_min_global,t.k_br_L_global,t.k_br_R_global,t.k_near_global)
                    assert row['near']==row['i']or row['peak']==t.k_peak_global
                    delta=abs(row['G']-t.G_min)
                else:
                    t=tc[(tc.center==j)&(tc.n==n)&(tc.rate==m)].iloc[0]
                    assert row['i']==t.i and abs(row['lo']-t.lag_min)<1e-10
                    delta=abs(row['G']-t.G)
                assert delta<1e-15
                row.update(dg_archive=delta,nest_6400_abs=float(abs(common[::5]-x).max()))
                fine.append(row);data[team,j,n,m]=v
        for m in (32000,n):
            v,w=[data[team,j,n,m]for team in 'CN'];r,s=[z for z in fine if z['center']==j and z['n']==n and z['rate']==m]
            matching.append(dict(**lab(j,n),rate=m,min_shift=s['i']-r['i'],near_shift=s['near']-r['near'],peak_shift=s['peak']-r['peak'],
                        br_shift=s['left']-r['left'],q_shift=s['Q_between_i']-r['Q_between_i'],second_shift=s['second']-r['second'],far_shift=s['far']-r['far'],
                        err_G=abs(s['G']/r['G']-1),max_direct_rel=(mag(w[:,12:]-v[:,12:])/mag(v[:,12:])).max(),
                        max_direct_abs=mag(w[:,12:]-v[:,12:]).max(),max_canonical=mag((w[:,:4]-v[:,:4])/units).max(),
                        delta_L_share=s['share']-r['share'],delta_peak=s['peak_factor']-r['peak_factor']))
    oc=save('A_original',old);g=save('B1_timing',fine);p=save('B1_points',obs);cross=save('B1_matches',matching);save('B1_local',mins)
    print('A old records, local minima, switches, max difference',len(oc),len(b),len(br),oc.abs_dG.max())
    print(g[g.rate>32000][['team','center','n','i','G','left','lo','hi','near_delay','peak_factor','share','Q_lead']].to_string(index=False))
    print('Largest absolute differences',cross.iloc[:,5:].abs().max().to_dict())
    print('Cross step rates')
    for j,team in product((2,3),'CN'):
        a0,a1=[data[team,j,n,32000][:,12:]for n in grids];print(j,team,abs(mag(a0).min()/mag(a1).min()-1),np.argmax(mag(a0-a1)/mag(a1)),max(mag(a0-a1)/mag(a1)))
    print('B1 discrepancies vs direct',g.col_max.max())
if __name__=='__main__':
    obs=[];main()
