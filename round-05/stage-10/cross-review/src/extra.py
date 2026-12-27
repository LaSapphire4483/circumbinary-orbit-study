"""Additional preregistered ramps at equal midpoint. Preserve the core files."""
from integrate import *
extras={'short':(.5,1/1600),'medium':(.5,1/32),'quarter':(.5,.25)}
if __name__=='__main__':
    settings.update(extras)
    test(libopen())
    limit=time.monotonic()+300
    jobs=[(1300,n,name,limit) for n in [64000,32000] for name in extras]
    assert all(not path(*job[:3]).exists() for job in jobs)
    with get_context('fork').Pool(4) as pool:pool.map(follow,jobs,chunksize=1)
