"""Side-by-side audit of registered branches and optional post-exchange sensitivity tests."""
from clocks import *
from scales import wrap
from functools import lru_cache
@lru_cache(None)
def get(f):
    q=np.load(f)['states'];r,d=clocks(q)
    b=q[:,1]-q[:,0];p=q[:,3]-(q[:,0]+q[:,1])*.5
    eb,lb,ab=orb(b);ep,lp,ap=orb(p);theta=np.arctan2(b[:,1],b[:,0])
    return dict(q=q,d=d,T=r['raw'],p=p,ab=ab,theta=theta,e=abs(ep),a=ap,
        psi10=wrap(np.degrees(10*lp-2*theta-8*np.angle(ep))),psi11=wrap(np.degrees(11*lp-2*theta-9*np.angle(ep))))
def pair(name,f,g):
    x,y=get(f),get(g)
    d=x['d']-y['d']
    def onset(t):
        a=first(abs(d)>t);return a+1300 if a>=0 else -1
    b=x['theta']-y['theta']
    data=pd.DataFrame(dict(pair=name,edge=np.arange(1300,1501),T1=x['T'],T2=y['T'],theta1=x['d'],theta2=y['d'],
        delta=d,binary_rad=np.arctan2(np.sin(b),np.cos(b)),delta_ab=x['ab']-y['ab'],delta_separation=np.linalg.norm(x['q'][:,1,:2]-x['q'][:,0,:2],axis=1)-np.linalg.norm(y['q'][:,1,:2]-y['q'][:,0,:2],axis=1),
        delta_planet_AU=np.linalg.norm((x['q']-y['q'])[:,3,:2],axis=1),delta_a=x['a']-y['a'],delta_e=x['e']-y['e'],
        delta_psi10=wrap(x['psi10']-y['psi10']),delta_psi11=wrap(x['psi11']-y['psi11'])))
    s=dict(pair=name,T1=x['T'],T2=y['T'],over1=onset(1),over10=onset(10),over90=onset(90),
        d1301=d[1],d1303=d[3],d1395=d[95],d1400=d[100],d1405=d[105],binary1400=data.binary_rad[100],ab1400=data.delta_ab[100],source1=str(f),source2=str(g))
    return data,s
def main():
    audit=pd.read_csv('audit.csv',dtype={'setting':str})
    find=lambda a,c:audit[(audit.arm==a)&(audit.setting==str(c))].source.item()
    r10=lambda a,n:Path('reference')/f'{a}_{n}000.npz'
    post=lambda a,n:Path('extra')/f'{a}_{n}000.npz'
    rk=lambda n:f'rk8_{n}k'
    data=[];stats=[]
    def compare(name,src1,src2):
        df,s=pair(name,src1,src2);data.append(df);stats.append(s)
        return df
    for arm,other in [('ramp010_m050','w10'),('ramp050_m025','ramp25')]:
        for k in (64,96,128,160):
            compare(f'{other}-N{k}-C{k}',find(arm,rk(k)),r10(other,k))
            if k!=160:
                compare(f'{other}-N{k}-N160',find(arm,rk(k)),find(arm,rk(160)))
                compare(f'{other}-C{k}-C160',r10(other,k),r10(other,160))
        for s in ['tol12','tol13','tol14','tol145','rk8_192k']:
            compare(f'{other}-N{s}-N160',find(arm,s),find(arm,rk(160)))
    matches=[]
    for team,arms,settings0 in [('Neon',['ramp025_m050','base','ramp050_m050'],['tol12','tol13','tol14',rk(64),rk(96),rk(128),rk(160)]),('Codex',['qcos','base','hcos'],[48000,96000])]:
        for c in settings0:
            q,b,h=[find(a,c) for a in arms]
            df=compare(f'{team}-{c}-half-quarter',h,q)
            gap=get(h)['T']-get(q)['T']
            matches.append(dict(team=team,setting=c,quarter=get(q)['T'],base=get(b)['T'],half=get(h)['T'],gap=gap,years=gap*H,**df.iloc[1][['delta_a','delta_e','delta','delta_psi10','delta_psi11']].to_dict()))
    matches=pd.DataFrame(matches);matches.to_csv('smooth.csv',index=False);print(matches.to_string(index=False))
    for name,cn in [('ramp025_m050','qcos'),('ramp050_m050','hcos'),('base','base')]:
        compare(f'{cn}-N96-C96',find(name,rk(96)),find(cn,96000))
    for na,a,k in [('bisect_m5025625','left',96),('bisect_m5026250','right',96),('bisect_m5025625','left',128),('bisect_m5026250','right',128),('scan_m4970','early',128),('scan_m4980','early2',128)]:
        if post(a,k).exists():compare(f'{a}-N{k}-C{k}',find(na,rk(k)),post(a,k))
    compare('early-N96-C96',find('scan_m4970',rk(96)),r10('m497',96))
    for k in (96,128):
        for a in ['mass','tracer','both']:
            if post(a,k).exists():
                compare(f'{a}-C{k}-ordinary',post(a,k),r10('w10',k))
                if a=='tracer':assert np.array_equal(get(post(a,k))['q'][:,:3],get(r10('w10',k))['q'][:,:3])
                if a=='both':assert np.array_equal(get(post(a,k))['q'][:,:3],get(post('mass',k))['q'][:,:3])
        if post('both',k).exists() and post('mass',k).exists():compare(f'mass-both-{k}',post('mass',k),post('both',k))
    x=pd.DataFrame(stats)
    print(x[x.pair.str.match('.*N160-C160|w10-.*64-.*160|left|right|early|mass|tracer|both')].iloc[:,:13].to_string(index=False))
    x.to_csv('milestones.csv',index=False)
    full=pd.concat(data)
    full.to_csv('traces.csv.gz',index=False,compression=dict(method='gzip',mtime=0))
    print(full[(full.pair=='w10-N160-C160')&full.edge.isin([1301,1395,1400,1405])].to_string(index=False))
if __name__=='__main__':main()
