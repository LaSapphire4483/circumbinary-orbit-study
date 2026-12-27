"""Optional, only when the frozen first batch did not reach every requested endpoint."""
from run import *
from shutil import copyfile
def more(job):
    f,limit=job; lib=getlib();t0=time.monotonic()
    with np.load(f) as z:old={k:z[k] for k in z.files}
    start,n,sub=(int(old[x])for x in ('start','n','sub'))
    assert old['status']=='timeout' and old['arms'].tolist()==labels
    p=old['states'][-1].copy();first=start+len(old['states'])-1
    assert first<1500 and sub==16000
    states=[];metrics=[];trans=[];con=[]
    bad=old['bad'].copy();when=old['when'].copy();last=old['last'].copy()
    assert np.all(last[bad==0]==first)
    wind=np.hanning(1600);wind/=wind.sum()
    buf=np.full((sub+3,11,4),-87654.0);out=buf[1:-1]
    for k in range(first,1500):
        if time.monotonic()>=limit:break
        kick(p,H);c0=constants(p);out[0]=p;initial=p.copy();out[1:]=np.nan
        m=np.zeros((8,24))
        ret=lib.solve(p,n,H/n,C12,B12,dc.C[:12].copy(),out[1:],bad,when,k-start,omegaH,sub)
        assert ret==0 and np.all(buf[[0,-1]]==-87654.) and np.array_equal(out[0],initial)
        assert np.isfinite(out).all() and np.array_equal(out[-1],p)
        assert not np.any(out[1:]==-87654.)
        lib.metrics(out,sub,k-start,bad,when,n,m)
        c1=constants(p);kick(p,H);con.append(abs(c1/c0-1))
        assert np.isfinite(p[:3]).all()
        last[bad==0]=k+1
        m[bad!=0]=np.nan
        metrics.append(m)
        with np.errstate(invalid='ignore',divide='ignore'):
            z=measures(out[sub//1600::sub//1600])[0]
        z[:,bad!=0]=np.nan;trans.append(wind@z);states.append(p.copy())
        if (k-first+1)%50==0:print(f.name,'reached',k+1,flush=True)
    if not states:return
    status='ok' if first+len(states)==1500 else 'timeout'
    for tag,arr in [('states',states),('stats',metrics),('con',con),('trans',trans)]:
        old[tag]=np.concatenate([old[tag],arr]) if len(old[tag]) else np.array(arr)
    assert not np.any((old['bad']>0)&(old['last']!=last))
    old.update(last=last,bad=bad,when=when,elapsed=float(old['elapsed'])+time.monotonic()-t0,status=status)
    dest=Path('part2')/f.name
    np.savez_compressed(dest,**old)
    print(f.name,first,'->',first+len(states),status,'s',round(time.monotonic()-t0,2),flush=True)
if __name__=='__main__':
    tic=time.monotonic()
    directory=Path('part2/partial');directory.mkdir(exist_ok=True)
    jobs=[]
    for s in STARTS:
        for n in STEPS:
            original=Path(f'part2/s{s}_{n}.npz')
            saved=directory/original.name
            if not saved.exists() and np.load(original)['status']=='timeout':
                copyfile(original,saved)
            if saved.exists():
                remaining=1500-s-len(np.load(saved)['states'])+1
                jobs.append((remaining*n,saved))
    jobs.sort(reverse=True)
    print('queued',jobs,flush=True)
    if jobs:
        with get_context('fork').Pool(4)as pool:pool.map(more,[(p,tic+833)for _,p in jobs],chunksize=1)
    print('wall',time.monotonic()-tic)
