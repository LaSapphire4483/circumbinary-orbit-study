"""Compare the common grid. A matching interval shares at least one inside sample. No time interpolation."""
from base import *
from itertools import combinations
def distance(t,x,y,key):
    gap=abs(x-y);i=np.argmax(gap)
    def first(a):
        z=np.where(gap>a)[0]
        return float(t[z[0]])if len(z)else -1
    return dict(**key,from_t=t[0],cut=t[-1],init=gap[0],end=gap[-1],peak=gap[i],at=t[i],rms=np.mean(gap**2)**.5,over1=first(1.),over5=first(5.),over10=first(10.),over90=first(90.),outside_disagreements=np.sum((abs(x)>180)!=(abs(y)>180)))
def compare():
    r=read('B-visits.csv');s=read('B-cadence.csv')
    pairs=[];dif=[];flags=[];br=[];gp=[];match=[];limits=[]
    for a in arms:
        start,l,m=spec[a];t=start+np.arange(l*m+1)/m
        g={(team,n):dict(load(L/f'B-{team}-{a}-{n}.npz'))for team in 'CN'for n in grids}
        for obs in ('canonical','velocity'):
            for (ta,na),(tb,nb) in combinations(g,2):
                if ta!=tb and na!=nb:continue
                z=g[ta,na];w=g[tb,nb]
                key=dict(arm=a,obs=obs,left=ta+str(na//1000),right=tb+str(nb//1000),basis='grid' if ta==tb else 'program')
                v=z[obs];y=w[obs]
                p=z['edge_'+obs];q=w['edge_'+obs]
                pairs.append(distance(t,v,y,dict(**key,rate=m)))
                k=0 if a in 'FX' else 200
                ed=1300+np.arange(len(p))
                pairs.append(distance(ed[k:],p[k:],q[k:],dict(**key,rate=1)))
                if a in 'YD':
                    pairs.append(distance(t[::4],v[::4],y[::4],dict(**key,rate=64)))
                    for edge0,edge1 in [(1300,1500),(1500,1600),(1600,1700),(1700,1800),(1800,1900)]:
                        ix=(ed>=edge0)&(ed<=edge1);gp.append(distance(ed[ix],p[ix],q[ix],key))
                if a in 'FX':
                    for width in (0,1,5):
                        def visits(tm,n):
                            return r[(r.arm==a)&(r.obs==obs)&(r.team==tm)&(r.n==n)&(r.rate==m)&(r.width==width)]
                        r1=visits(ta,na);r2=visits(tb,nb)
                        has=(np.maximum(r1.back.to_numpy()[:,None],r2.back.to_numpy()[None,:])<np.minimum(r1.exit.to_numpy()[:,None],r2.exit.to_numpy()[None,:]))
                        cnt1=has.sum(1);cnt2=has.sum(0)
                        solo=(cnt1[:,None]==1)&(cnt2[None,:]==1)&has
                        ii,jj=np.where(solo)
                        dt=max([abs(r1.iloc[i].back-r2.iloc[j].back)for i,j in zip(ii,jj)],default=np.nan)
                        de=max([abs(r1.iloc[i].exit-r2.iloc[j].exit)for i,j in zip(ii,jj)],default=np.nan)
                        match.append(dict(**key,width=width,leftvis=len(r1),rightvis=len(r2),overlapping_pairs=has.sum(),one_to_one=solo.sum(),left_only=(cnt1==0).sum(),right_only=(cnt2==0).sum(),splits=(cnt1>1).sum(),mergers=(cnt2>1).sum(),max_back_gap_days=dt*H*365.25,max_exit_gap_days=de*H*365.25))
                        for (_,rr),num in zip(r1.iterrows(),cnt1):
                            if num!=1:dif.append(dict(**key,width=width,series='left',back=rr.back,exit=rr.exit,overlaps=num,depth=rr.depth))
                        for (_,rr),num in zip(r2.iterrows(),cnt2):
                            if num!=1:dif.append(dict(**key,width=width,series='right',back=rr.back,exit=rr.exit,overlaps=num,depth=rr.depth))
            for side,n in g:
                if a not in 'FX':continue
                test=s[(s.arm==a)&(s.team==side)&(s.n==n)&(s.obs==obs)&(s.width==0)&(s.rate>=8000)].sort_values('rate')
                gap=max(abs(g[side,96000][obs]-g[side,128000][obs]))
                f=np.ptp(test['first']);d=np.ptp(test['last']);z=np.ptp(test['returns'])
                limits.append(dict(team=side,arm=a,n=n,obs=obs,counts=' '.join(map(str,test['returns'])),span=z,first_days=f*H*365.25,last_days=d*H*365.25,grid_gap=gap,count_ok=z<=1,first_ok=f<=1/8000+1e-11,last_ok=d<=1/8000+1e-11,gap_ok=gap<.5))
    write('B-separation',pairs);write('B-windows',gp);write('B-matching',match);write('B-nonunique',dif);write('B1-preregistered',limits)
if __name__=='__main__':compare()
