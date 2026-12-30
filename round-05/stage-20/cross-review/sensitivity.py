"""After sealing only. Use the common 256 grid for all strengths, not to time subgrid events."""
from common import *
import timing
import balance
balance.precision=[]
from balance import load_native,internal
def rescore():
    records=[];coarse=read(P/'supplement/coarse.csv')
    for j,n in product((2,3),grids):
        r=load_native(j,n)
        for k in range(3):
            sl=slice(9*256,11*256+1)
            for team in 'CN':
                z,M,D=[x[sl]for x in r[team][0][k]]
                a,b=ab(M,j)
                d=mag(a)-mag(b);g=mag(D);m=g.argmin();md=d.argmin()
                br=np.flatnonzero(d[1:]*d[:-1]<=0)
                rec=dict(**lab(j,n),team=team,model=internal[k],npts=len(d),i=m,G=g[m],i_d=md,min_d=d.min(),max_d=d.max(),brackets=len(br),first=int(br[0])if len(br)else -1)
                if team=='C':
                    c=coarse[(coarse.center==j)&(coarse.n==n)&(coarse.model==internal[k])].iloc[0]
                    assert m==c.i and g[m]==c.G and len(br)==c.brackets
                records.append(rec)
    f=save('posthoc_coarse',records)
    print(f.groupby('model')[['min_d','G','brackets']].agg(['min','max']))
    both=f[f.team=='N'].merge(f[f.team=='C'],on=['center','n','model'],suffixes=['N','C'])
    print('coarse',len(both),'same minimum index',sum(both.iC==both.iN),'same crossing',sum(both.firstC==both.firstN))
    v=read('B1_points.csv')
    e=v.query('stage=="B1" and n==128000 and rate==128000 and center==3').copy()
    e['delta_deg']=np.degrees(2*np.arcsin(np.sqrt(e.Q/(4*e.A*e.B))))
    e['G2_gap']=e.G**2-(e.L+e.Q)
    e['algebra_relative']=abs(e.G2_gap)/(e.G**2)
    e.to_csv('posthoc_local.csv',index=False)
    print(e[e.team=='N'][['role','d','L','Q','delta_deg','G','G2_gap','L_central_per_day','Q_central_per_day']].to_string(index=False))
    print('point minima by implementation')
    r=read('B1_timing.csv')
    print(r[(r.center==3)&(r.n==128000)&(r.rate==128000)][['team','lo','hi','peak_factor','G','deltaL','deltaQ','deltaG2','share']].to_string(index=False))
if __name__=='__main__':rescore()
