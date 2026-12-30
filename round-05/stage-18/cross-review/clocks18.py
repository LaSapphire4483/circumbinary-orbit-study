"""Rebuild all corrected clock entries from Stage 17 states and earlier histories."""
from inputs18 import *
from functools import lru_cache
@lru_cache(None)
def prior(seed,src):
    a=get('Y',seed[0],int(seed[1:])*1000,True)[0]
    file=F18/'stage-16'/('codex/data/Y_'+seed+'_128000.npz' if src=='C' else 'neon/data/b_states/b16_Y_'+seed+'_fut128000.npz')
    with load(file)as u:b=u['state' if src=='C'else 'planet_edges']
    assert equal(a[0],history[-1,3]) and equal(a[-1],b[0])
    return np.vstack([a[:-1],b])
def trace(seed,src,epoch,x):
    old=prior(seed,src)
    assert equal(old[epoch-1300],x[0])
    u=np.vstack([old[:epoch-1300],x]);t=np.arange(1300,1300+len(u))
    b=q[:len(t)];ret=[]
    for v in (u,physical(u,b,'Y',t)):
        yy=unwrap(obs(v,b)[0],prev[-1]);assert abs(yy).max()<180;ret.append(yy)
    return t,ret
def recheck():
    orig=read(PRI/'neon/data/b1_events.csv');fixed=read(N18/'corrections/b1_events_corrected.csv')
    f=read(N18/'corrections/persist3_16rows_diff.csv').set_index('job_id')
    c=read(PRI/'cross-review/persist3_alignment.csv').set_index('id')
    assert len(orig)==len(fixed)==64 and len(f)==len(c)==16
    rows=[]
    for seed,src,n,epoch in product(['C128','N96'],'CN',grids,[1720,1800]):
        name=f'{seed}_{epoch}_{src}_base_{n}'
        with load(PRI/'neon/data/b1_states'/(name+'.npz'))as z:x=z['planet_edges']
        t,(a,b)=trace(seed,src,epoch,x)
        assert t[-1]==1900
        slices=np.lib.stride_tricks.sliding_window_view(a,3)
        for label,z,time,ex in [('raw',a,t,abs(a)>180),('phys_raw',b,t,abs(b)>180),
              ('med3',np.median(slices,axis=1),t[1:-1],abs(np.median(slices,axis=1))>180),
              ('persist3',a[:-2],t[:-2],(abs(slices)>180).all(axis=1))]:
            filt=time>=epoch;idx=np.flatnonzero(filt)[np.argmax(abs(z[filt]))]
            now=fixed.query('job_id==@name and clock==@label').iloc[0]
            oldrow=orig.query('job_id==@name and clock==@label').iloc[0]
            assert not ex.any() and not now.crossed and now.first_cross_seg==-1 and now.n_returns==now.n_reexits==0 and now.direction=='none'
            assert now.censoring=='right_censored_uncrossed' and now.valid_last_seg==time[-1] and now.peak_seg==time[idx]
            assert abs(now.final_deg-z[-1])<1e-8 and abs(now.peak_abs_deg-abs(z[idx]))<1e-8
            if label=='persist3':
                assert time[-1]==1898 and abs(oldrow.final_deg-a[-1])<1e-8 and abs(z[-1]-c.loc[name].at_1898)<1e-8
                assert abs(f.loc[name].new_final_deg_1898-z[-1])<1e-8 and abs(f.loc[name].old_final_deg_1900-oldrow.final_deg)<1e-8
                assert abs(f.loc[name].correction_new_minus_old_deg-(z[-1]-a[-1]))<1e-8
            else:
                for k in ['final_deg','peak_abs_deg','peak_seg','valid_last_seg','first_cross_seg','n_returns','n_reexits']:assert abs(now[k]-oldrow[k])<1e-9
            rows.append(dict(id=name,clock=label,last_valid=int(time[-1]),prior_value=oldrow.final_deg,corrected=now.final_deg,rescored=z[-1],change=now.final_deg-oldrow.final_deg,
              residual=abs(now.final_deg-z[-1]),peak=abs(z[idx]),peak_at=time[idx],first=-1,direction='none',returns=0,reexits=0,right_censored=True))
    v=write('clocks17',rows);print(v.groupby('clock').agg({'change':lambda a:abs(a).max(),'residual':'max','last_valid':'min'}))
    print(v.iloc[abs(v.change).argmax()].to_dict())
def synthetic():
    sys.path.insert(0,str(N18/'src'))
    from fix_s17_persist3 import score_clock_fixed,run_synthetic_unit_tests
    assert all(z['passed']for z in run_synthetic_unit_tests())
    tests=[]
    for n in range(8):
        count=0;hit=0
        for seq in product((-181.,-180.,180.,181.),repeat=n):
            u=np.array(seq);z=score_clock_fixed(u,100+np.arange(n),'persist3');count+=1
            if n<3:
                assert not z['crossed'] and np.isnan(z['valid_last_seg']);continue
            assert z['valid_last_seg']==100+n-3 and z['final_deg']==seq[-3]
            runs=[j for j in range(n-2) if min(abs(e)for e in seq[j:j+3])>180]
            assert bool(z['crossed'])==bool(runs)
            if runs:
                hit+=1;first=runs[0];assert z['first_cross_seg']==100+first and z['direction']==('+'if seq[first]>0 else '-')+'180'
                assert z['first_cross_signs']==''.join('+'if x>0 else '-'for x in seq[first:first+3])
                starts=[i for i in runs if i-1 not in runs]
                returns=[i+1 for i in runs if i+1<n-2 and i+1 not in runs]
                assert z['n_returns']==len(returns) and z['n_reexits']==len(starts)-1
                for key,ids in [('return_stream_segs',returns),('return_raw_segs',[i+2 for i in returns]),('reexit_stream_segs',starts[1:])]:
                    assert z[key]==';'.join(str(100+i) for i in ids)
            else:assert z['first_cross_seg']==-1 and z['n_returns']==z['n_reexits']==0
        tests.append(dict(length=n,cases=count,crossing=hit))
    print('synthetic',write('clock_synthetic',tests).cases.sum())
if __name__=='__main__':recheck();synthetic()
