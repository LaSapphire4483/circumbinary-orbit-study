"""Replay the sealed 64k Codex trajectory. Change sample placement only after bit-level checks."""
from audit import *
from projection import harmonics
def matched(arm,until):
    n=64000
    lib=libopen()
    with np.load(C/f'part1/{arm}_{n}.npz') as z:
        edges=z['states'];dense=z['dense']
    first=edges[0].copy()
    q=np.empty((n+1,4,4));v=np.empty((n+1,8))
    l,span=ticks(arm,n)
    thin=[];rows=[]
    for j in range(until-1360):
        assert np.array_equal(first,edges[j])
        q[0]=first;kick(q[0],H)
        assert lib.run(q,n,H/n,matrix,weights,nodes,j,l,span)==0
        assert np.array_equal(q[1000::1000],dense[j])
        first=q[-1].copy();kick(first,H)
        assert np.array_equal(first,edges[j+1])
        assert lib.obs(q,n,j,l,span,1,v)==0
        # Match Neon's sampling at the edge before contraction. Include exact edge only once.
        q[0]=edges[j];q[-1]=first
        obs=np.zeros_like(v)
        assert lib.obs(q,n,j,l,span,1,obs)==0
        k=obs[::4,4:].copy()
        thin.append(k[:-1])
    buf=np.vstack(thin+[k[-1:]])
    for window,t in [('strict_pre',until-1),('incl_cross',until)]:
        for pairid,pair in enumerate(('10_11','11_12')):
            for stride,offsets in [(1,[0]),(4,range(4)),(16,range(0,16,4)),(32,range(0,32,8)),(64,range(0,64,16))]:
                for off in offsets:
                    a=buf[off:16000*(t-1360)+1:stride]
                    valid=np.isfinite(a[:,pairid]); peak=np.nanargmax(a[:,pairid])
                    rows.append(dict(arm=arm,pair=pair,window=window,stride=stride,offset=off,
                                        peak=a[peak,pairid],peak_edge=1360+(off+stride*peak)/16000,
                                        joint=int(a[valid,2+pairid].sum()),over=int((a[:,pairid]>1.).sum())))
    return pd.DataFrame(rows)
def verify_widths():
    rows=[]
    table=pd.read_csv(N/'p1_1360_overlap_windows.csv')
    for r in table.itertuples():
        if not r.active:continue
        k=int(r.pair.split('_')[0])
        h,e,w=r.alpha_at_peak,r.e_at_peak,r.w_k_at_peak
        half=lambda i:np.sqrt((w if i==10 else 1)*(16/3)*abs(harmonics(e,h,i,1024,False)[0][-1]))
        s=(half(k)+half(k+1))/(2*h*((.5*(k+1))**(2/3)-(.5*k)**(2/3)))
        rows.append(dict(arm=r.arm,setting=r.cfg_name,pair=r.pair,window=r.window,neon=r.S_peak,reconstructed=s,abs_err=abs(s-r.S_peak),
                         reported_active_yr=r.active_dur_yr,over_days=r.dur_S_gt1_days,joint=r.joint_occ_samples))
    t=pd.DataFrame(rows);t.to_csv('neon_width_audit.csv',index=False)
    print('Reconstructed',len(t),'active peaks, max error',t.abs_err.max(),flush=True)
    assert t.abs_err.max()<1e-8
if __name__=='__main__':
    verify_widths()
    results=pd.concat([matched('full',1416),matched('base',1386)])
    raw=pd.read_csv(N/'p1_1360_cadence_offset.csv')
    key=['pair','window','stride','offset']
    merge=raw.merge(results[results.arm=='full'],on=key,validate='many_to_one')
    assert len(merge)==len(raw)==136 and not (merge.peak>=1).any() and not (merge.S_peak>=1).any()
    assert (merge.joint==0).all() and (merge.joint_occ_samples==0).all()
    results.to_csv('cadence_replay.csv',index=False)
    merge.to_csv('matched_offsets.csv',index=False)
    print(results[results.stride==1].to_string(index=False))
