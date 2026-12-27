"""Re-integrate three arms on two 4-segment windows, preserving both step sizes."""
from audit import *
from projection import series
import subprocess,tempfile
data=dest.parent/'neon'/'data'
b=pd.read_csv(data/'p2_all_runs.csv')
diag=json.loads((data/'p2_psi11_aliasfree_check.json').read_text())
def single(job):
    ph,window,arm,n,edge,deadline=job
    ref=diag[f'p{ph:02d}_base']
    start=ref['seg_window'][0] if window=='published' else edge-4
    w=int(arm!='history')*1000
    arch=np.load(data/'p2_states'/f'p2_p{ph:02d}_L20_w11_{w:04d}_tol13.npz')['states']
    p=arch[start-1230].copy()
    spec=np.array([[float(arm=='no10'),float(arm in ('switch','history'))+.5*float(arm=='half'),float(arm=='no12'),20.]])
    step=16000
    q=np.empty((step*4+1,4,4));q[0]=p
    err=np.zeros(1);bad=np.zeros(1,np.int32)
    for seg in range(4):
        assert time.monotonic()<deadline
        kick(p,H)
        rc=lib.segment(p,H/n,n,4,spec,q[1+seg*step:1+(seg+1)*step],err,bad)
        if rc or bad[0]:raise ValueError((job,seg,rc,bad))
        kick(p,H)
    assert np.isfinite(q).all()
    z,lp,a=orb(q[:,3]-q[:,:2].mean(1))
    lb=np.unwrap(np.arctan2(*(q[:,1,:2]-q[:,0,:2]).T[::-1]))
    def net(x):return (x[-1]-x[0])/(2*np.pi)
    row=dict(phase=ph,window=window,arm=arm,n=n,first=start,end=start+4,loss_edge=edge,gap_yr=(edge-start-4)*H,
            max_e=abs(z).max(),min_e=abs(z).min(),max_sma=a.max(),min_sma=a.min(),stop=bad[0],residual=err[0],
            binary_turns=net(lb),samples_per_binary=step*4/net(lb),
            end_au=np.linalg.norm(p[-1,:2]-arch[start+4-1230,-1,:2]) if arm in ('base','history') else np.nan)
    h=history(ph,1230)
    before=np.concatenate([h[:1230],arch[:start-1230]])
    seq=np.concatenate([before,q[::step]])
    ext=calc(seq)
    row.update(outer_hit=ext['seg_unlock'],outer_end=ext['final_angle_deg'])
    if arm=='base' and window=='last':
        d=np.linalg.norm(q[:,1,:2]-q[:,0,:2],axis=1)
        h={k:np.sqrt(16/3*abs(series(abs(z),d/(2*a),k)))*a for k in (10,11,12)}
        for j in (10,12):
            sep=d*abs((11/2)**(2/3)-(j/2)**(2/3))
            ratio=(h[11]+h[j])/sep
            above=ratio>1
            runs=np.diff(np.r_[0,above,0])
            intervals=np.flatnonzero(runs==-1)-np.flatnonzero(runs==1)
            row[f's{j}_max']=ratio.max()
            row[f's{j}_frac']=above.mean()
            row[f's{j}_long_yr']=intervals.max(initial=0)*H/step
    for k in (10,11,12):
        psi=np.unwrap(k*lp-2*lb-(k-2)*np.angle(z))
        row[f'turns{k}']=net(psi)
        row[f'max_step{k}']=abs(np.diff(psi)).max()
        if k!=11:continue
        dt=H/step;t=np.arange(len(psi))*dt
        m=int(round(.5/dt));m+=1-m%2
        cs=np.r_[0,np.cumsum(psi-psi[0])]
        sm=(cs[m:]-cs[:-m])/m
        ts=t[m//2:len(t)-m//2]
        y=sm-np.polyval(np.polyfit(ts,sm,1),ts)
        sp=abs(np.fft.rfft(y*np.hanning(len(y))))
        peak=np.argmax(sp[1:])+1
        row.update(range_deg=np.degrees(np.ptp(psi)),sm_range_deg=np.degrees(np.ptp(sm)),
           peak_bin=peak,peak_yr=len(y)*dt/peak)
        if arm in ('base','history') and window=='published':
            other=diag[f'p{ph:02d}_'+('base' if arm=='base' else 'w11_0000')]
            row.update(archive_turns=other['net_turns_psi11'],archive_range=other['total_p2p_psi11_deg'])
        trace=pd.DataFrame(dict(t=t,turns=(psi-psi[0])/(2*np.pi),sm=np.pad(sm/(2*np.pi),m//2,constant_values=np.nan)))
        trace.iloc[::20].to_csv(dest/'traces'/f'p{ph}_{window}_{arm}_{n}.csv.gz',index=False,float_format='%.10g',compression={'method':'gzip','mtime':0})
    return row
if __name__=='__main__':
    deadline=time.monotonic()+88
    (dest/'traces').mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        body=Path('src/map.c').read_text()
        assert body.count('n/1600')==2
        name=tmp+'/dense.so'
        subprocess.run('gcc -Wall -Wextra -O3 -march=native -fno-math-errno -ffp-contract=off -fPIC -shared -DARMS=1 -Isrc -x c - -o'.split()+[name,'-lm'],input=body.replace('n/1600','n/16000').encode(),check=True)
        lib=ct.CDLL(name)
        lib.segment.argtypes=[A,D,I,I,A,A,A,J];lib.segment.restype=I
        jobs=[]
        for ph in (1,6,9):
            edge=int(b[(b.phase==ph)&(b.max_L==20)&(b.arm=='w11_1000')&(b.rtag=='tol13')].seg_unlock.item())
            for window in ('published','last'):
                for arm in (('base','switch','history','no10','no12','half') if window=='last' else ('base','switch','history')):
                    for n in (32000,64000):jobs.append((ph,window,arm,n,edge,deadline))
        with get_context('fork').Pool(4)as pool:rows=pd.DataFrame(pool.map(single,jobs,chunksize=1))
        out=dest/'angles.csv'
        if out.exists():
            prev=pd.read_csv(out)
            cmp=prev.merge(rows,on=['phase','window','arm','n'])
            assert len(cmp)==len(prev)
            np.testing.assert_allclose(cmp.turns11_x,cmp.turns11_y,atol=1e-7,rtol=0)
        rows.to_csv(out,index=False)
        print(rows[rows.n==64000][['phase','window','arm','gap_yr','turns11','range_deg','sm_range_deg','peak_yr','archive_turns','end_au']].round(4).to_string(index=False))
