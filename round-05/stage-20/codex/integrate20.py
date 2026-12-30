from solver import *
def project(v,j):
    p=v[:,:24].reshape(-1,6,4)
    y=p[:,0];D=p[:,5]/units
    M=(p[:,1:5]/units).transpose(0,2,1)
    a=centres.iloc[j].alpha
    x=(M@vec(centres.iloc[j],'t'))*np.sqrt(1-a*a)
    z=(M@vec(centres.iloc[j],'n'))*a
    return np.column_stack((y,x,z,D,norm(D-M@v0[j])))
def run(job):
    j,n,stop=job
    file=Path('raw')/f'pair_{j}_{n}.npz';assert not file.exists()
    q=start(j);samples=[];old=[oldsamples(j,n,k)for k in range(2)]
    masks=[];checks=[];dense=[];native=[];fault=0
    for s in range(1720,1740):
        if time.monotonic()>=stop:fault=-100;break
        t=time.monotonic();g=grid(s)
        m=n if j>=2 and s in (1729,1730)else 256
        before=q.copy()
        fault,block,diag=runseg(j,n,q,g,s,m)
        checks.append(np.r_[diag,time.monotonic()-t])
        if fault or diag[12]!=n or not same(q,block[-1]):
            if not fault:fault=-101
            break
        y=block[m//256-1::m//256].copy();samples.append(y)
        flags=[same(y[:,24*k:24*k+24],old[k][s-1720].reshape(256,24))for k in range(2)]
        if m==n:
            with np.load(oldfile(j,n,0))as z:
                flags.append(same(block[n//6400-1::n//6400,:24],z['extra'][s-1729].reshape(6400,24)))
            if s==1729:dense.append(project(before[None],j))
            dense.append(project(block[n//32000-1::n//32000],j))
            for lo,hi in windows:
                l=max(0,lo*n//1000-(s-1729)*n);h=min(n,hi*n//1000-(s-1729)*n)
                if h>=l:
                    if l==0:l=1
                    native.append(project(block[l-1:h],j))
        else:flags.append(True)
        masks.append(flags)
    y=np.asarray(samples).reshape(-1,256,104);mask=np.array(masks).reshape(-1,3)
    data=dict(initial=start(j),n=n,j=j,stats=np.array(checks),complete=1720+len(y),rc=fault,exact=mask,
        half=y[:,:,48:72],split=y[:,:,72:].reshape(-1,256,2,2,2,4),inputs=[sha(oldfile(j,n,k).read_bytes())for k in (0,1)],
        hash20=[sha(y[:,:,k*24:k*24+24].tobytes()) for k in (0,1)])
    if not mask.all() or fault:data['endpoints']=y[:,:,:48]
    if dense:data['common']=np.vstack(dense)
    if native:data['native']=np.vstack(native)
    np.savez_compressed(file,**data)
    return j,n,fault,len(y),mask.all()
if __name__=='__main__':
    assert Path('records/pilot20.log').read_text().endswith('PASSED\n')
    st=time.monotonic()
    print('Begin',time.strftime('%FT%T%z'),flush=True)
    with mp.get_context('fork').Pool(4)as p:
        for row in p.imap_unordered(run,[(j,n,st+3600)for n in grids[::-1]for j in (3,2,1,0)],chunksize=1):
            print(row,time.monotonic()-st,flush=True)
    print('End',time.strftime('%FT%T%z'),flush=True)
