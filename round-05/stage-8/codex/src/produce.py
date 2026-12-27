from core import *
# Columns are fractions removed at k=10,11,12 and spatial order.
spec=[[0,1-w/8,0,20] for w in range(9)]+[[int(k==10),1-w,int(k==12),20] for k in (10,12)for w in (0,.5,1)]
def prod():
    t0=time.monotonic()
    jobs=[(ph,1230,1500,n,4,spec,f'part2/p{ph}_{n}.npz',t0+590) for ph in [1,6,9] for n in (64000,32000)]
    assert not any(Path(job[6]).exists() for job in jobs)
    with get_context('fork').Pool(4) as pool:pool.map(integrate,jobs,chunksize=1)
    print('wall',time.monotonic()-t0)
if __name__=='__main__':prod()
