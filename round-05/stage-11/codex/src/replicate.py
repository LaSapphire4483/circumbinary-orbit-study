from score import *
import integrate
def target(start,n,arm):
    assert start==1300
    return Path('part1')/f'{arm}_{n}.npz'
def main():
    settings.update({'quarter':(.5,.25)})
    jobs=[(1300,n,a) for n in [96000,48000] for a in ['quarter','ramp50','base']]
    if 'run' in sys.argv:
        assert all(not target(*args).exists() for args in jobs)
        build('flow')
        test(libopen())
        integrate.path=target
        limit=time.monotonic()+330
        with get_context('fork').Pool(4) as pool:pool.map(follow,[(*job,limit) for job in jobs],chunksize=1)
    lib=libopen();items=[];segments=[]
    for job in jobs:
        row,g,_=load(target(*job),lib)
        items.append(row);segments.append(g)
    x=pd.DataFrame(items)
    x.to_csv('part1/events.csv',index=False)
    pd.concat(segments).to_csv('part1/segments.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    print(x[['arm','n','stop','status','raw','persist','med','velocity','returns']].to_string(index=False))
if __name__=='__main__':main()
