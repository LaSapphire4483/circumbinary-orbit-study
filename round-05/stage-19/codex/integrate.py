from engine import *
def one(job):
    key,deadline=job
    j,n,model=key
    y=initial(j);begin=y.copy();data=[];extra=[];checks=[];timeout=False
    filename=Path('raw')/(tags[key]+'.npz')
    assert not filename.exists()
    try:
        for edge in range(1720,1740):
            if time.monotonic()>deadline:
                timeout=True;break
            m=6400 if model=='Y'and j>=2 and edge in [1729,1730] else 256
            segment_data,stats=segment(y,grid(edge),n,model,edge,m)
            checks.append(stats)
            data.append(segment_data[m//256-1::m//256].copy())
            if m>256:extra.append(segment_data)
    except Exception as err:
        np.savez_compressed('records/failed_'+tags[key]+'.npz',error=str(err),initial=begin,samples=np.array(data),stats=np.array(checks),extra=np.array(extra))
        raise
    np.savez_compressed(filename,initial=begin,center=j,model=model,n=n,samples=np.array(data),extra=np.array(extra),stats=np.array(checks),timeout=timeout,stopped=1720+len(data),blocks=[hashes[s] for s in range(1720,1720+len(data))])
    return tags[key],len(data),timeout
if __name__=='__main__':
    assert Path('records/pilot.log').read_text().strip().endswith('PASSED')
    assert 'verified' in Path('records/input.log').read_text()
    st=time.monotonic()
    jobs=sorted(tags,key=lambda p:(p[1],p[2]),reverse=True)
    print('Launch',time.strftime('%FT%T%z'),len(jobs),flush=True)
    with mp.get_context('fork').Pool(4)as pool:
        for result in pool.imap_unordered(one,[(k,st+2400)for k in jobs],chunksize=1):print(*result,round(time.monotonic()-st,3),flush=True)
    print('End',time.strftime('%FT%T%z'),flush=True)
