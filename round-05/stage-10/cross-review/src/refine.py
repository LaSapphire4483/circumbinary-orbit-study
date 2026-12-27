from timing import *
import integrate
def refined(start,n,name):return Path('sensitivity')/f'{name}_{n}.npz'
arms=['medium','ramp25']
steps=[96000,128000]
def check():
    lib=libopen();rows=[];stats=[]
    for a in arms:
        for n in [32000,64000]+steps:
            f=refined(1300,n,a) if n in steps else path(1300,n,a)
            r,g,_=load(f,lib)
            q=np.load(f)['states']
            d=outer(np.concatenate([archive(9)[:1300],q]))[1][1300:]
            r['peak_angle']=max(abs(d))
            rows.append(r);stats.append(g)
    x=pd.DataFrame(rows)
    x.to_csv('sensitivity/events.csv',index=False)
    pd.concat(stats).to_csv('sensitivity/segments.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    print(x[['arm','n','stop','raw','persist','med','velocity','returns','peak_e','peak_angle']].to_string(index=False))
if __name__=='__main__':
    if 'run' in sys.argv:
        integrate.path=refined
        limit=time.monotonic()+260
        jobs=[(1300,n,name,limit) for n in steps for name in arms]
        assert all(not refined(*job[:3]).exists() for job in jobs)
        with get_context('fork').Pool(4) as pool:pool.map(follow,jobs,chunksize=1)
        integrate.path=path
    check()
