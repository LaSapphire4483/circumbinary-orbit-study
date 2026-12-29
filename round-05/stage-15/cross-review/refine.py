"""Post-seal sensitivity only. Same native integration steps. Change observation rate on the transition segments."""
from replay import run
from measurements import *
def one(job):
    a,side,n=job
    start,length=(1383,1) if a=='F' else (1422,2)
    z=load(L/f'B-{side}-{a}-{n}.npz')
    x,d=get(a,side,n)
    e,y=run(side,a,n,start,length,n,x[1])
    assert equal(e,x[1:2+length]) and equal(d[1:1+length],y[:,n//32000-1::n//32000])
    b=background2(start,length,n)
    t=start+np.arange(n*length+1)/n
    st=np.vstack((e[0],y.reshape(-1,4)))
    co=obs(st,b)
    checksafe(st,b,co)
    ve=obs(physical(st,b,a,t),b)
    rows=[];ev=[];dwell=[];details=[]
    for tag,g in [('canonical',co),('velocity',ve)]:
        key=dict(arm=a,team=side,n=n,obs=tag)
        th=unwrap(g[0],z[tag][32000]);gap=max(abs(th[::n//32000]-z[tag][32000:(length+1)*32000+1]))
        assert gap<1e-6
        r=measure(t,th,key,ev,dwell)
        r.update(grid_angle_gap=gap,exact=True)
        if a=='X':
            j=round((1423.1009375-start)*n)
            for i in range(j-12,j+13):
                details.append(dict(**key,t=t[i],index=i-j,theta=th[i],margin=180-abs(th[i]),seen32k=i%(n//32000)==0))
        rows.append(r)
    return rows,ev,dwell,details
def background2(start,length,n):
    b=np.empty((length,n,3,4))
    for j in range(length):
        g=grid(start+j)
        ck.interior15(addr(g),n,addr(b[j]));b[j,-1]=q[start+j-1299]
    return np.concatenate((q[start-1300:start-1299],b.reshape(-1,3,4)))
if __name__=='__main__':
    from multiprocessing import get_context
    with get_context('fork').Pool(2)as pool:ret=pool.map(one,[k for k in runs()if k[0] in 'FX'])
    for i,name in enumerate(('cadence','events','visits','late')):
        tbl=write('post-'+name,[row for x in ret for row in x[i]])
        print(name,len(tbl))
