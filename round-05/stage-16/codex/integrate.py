from driver import *
def probes():
    so=library()
    for root0,total in [(P,336),(Z,528)]:
        subprocess.run(['sha256sum','--quiet','-c','MANIFEST.sha256'],cwd=root0,check=True)
        last=None
        for j,(seg,n,i,fr,*target) in enumerate(list(csv.reader((root0/'probes.csv').open()))[1:]):
            if last!=seg:g=grid(int(seg));last=seg
            u=np.empty(12);so.probe12(g.ctypes.data,int(i),float(fr),int(n),u.ctypes.data)
            assert u.tobytes()==np.array(list(map(float.fromhex,target))).tobytes()
        assert j+1==total
        print(total,'probes exact',total*12,flush=True)
    for f in ('anchors.bin','finer.bin'):
        assert (P/f).read_bytes()[-192:]==(Z/f).read_bytes()[:192]
def run(job):
    arm,n,deadline,cache_dir=job;start=time.monotonic();so=library()
    orig=read(arm);state=orig.copy()
    dense=[];edges=[orig];stats=[];used=[];remain=np.ones(4,bool);timeout=False
    path=Path(cache_dir)/f'work_{arm}_{n}.npz'
    if path.exists():
        old=load(path)
        assert int(old['n'])==n and str(old['arm'])==arm and old['edges'][0].tobytes()==orig.tobytes()
        assert str(old['build'])==digest(Path('src/lanes.so').read_bytes())
        dense,edges,stats,used=map(list,(old['dense'],old['edges'],old['stats'],old['back']))
        assert used==[hashes[1500+i] for i in range(len(dense))]
        remain=old['active'];state=old['current']
        print('checkpoint resume',arm,n,len(dense),flush=True)
    for j in range(len(dense),400):
        if time.monotonic()>=deadline:timeout=True;break
        g=grid(1500+j)
        points,rec=segment(so,g,n,arm,state)
        rec[~remain]=np.nan
        remain &= rec[:,1]==0
        points[:,~remain]=np.nan
        edge=state.copy();edge[~remain]=np.nan
        state[~remain]=orig[~remain]
        edges.append(edge);dense.append(points);stats.append(rec);used.append(hashes[j+1500])
        if (j+1)%20==0 or not remain.all():
            print('done',arm,n,j+1,'legs',round(time.monotonic()-start,1),'s',flush=True)
            stage=path.with_suffix('.part')
            with stage.open('wb') as fp:
                np.savez(fp,arm=arm,n=n,dense=np.stack(dense),edges=np.stack(edges),stats=np.stack(stats),back=used,
                 active=remain,current=state,build=digest(Path('src/lanes.so').read_bytes()))
            stage.replace(path)
        if not remain.any():break
    for k,seed in enumerate(seeds):
        score=np.array(stats).reshape(-1,4,3)[:,k,:]
        count=int(np.nansum(score[:,1]==0));fail=count<len(stats)
        raw=np.asarray(dense).reshape(-1,256,4,4)[:count,:,k,:]
        snap=np.asarray(edges)[:count+1,k,:]
        assert raw[:, -1].tobytes()==snap[1:].tobytes() and np.isfinite(snap).all()
        dest=Path('data')/f'{arm}_{seed}_{n}.npz'
        with dest.open('xb')as fp:
            np.savez_compressed(fp,arm=arm,seed=seed,n=n,stop=1500+count,timeout=timeout and not fail,state=snap,dense=raw,
                stats=score[:count+int(fail)],back=used[:count+int(fail)])
if __name__=='__main__':
    assert len(sys.argv)==2 and not list(Path('data').glob('*.npz'))
    tmp=Path(sys.argv[1]).resolve();tmp.mkdir(exist_ok=True,parents=True)
    probes();tic=time.monotonic()
    with mp.get_context('fork').Pool(4)as pool:pool.map(run,[(a,n,tic+3000,tmp)for a,n in jobs],chunksize=1)
    print('elapsed',time.monotonic()-tic)
