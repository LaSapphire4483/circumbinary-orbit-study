"""Read-only comparison of all saved edge histories. No integration."""
import sys,json
sys.path.insert(0,'src')
from score import *
from initial_observer import observe
hist=archive(9)
C=Path('../codex');N=Path('../neon/data')
def clocks(a):
    traj=np.concatenate([hist[:1300],a])
    raw,d=outer(traj)
    hit=(np.arange(len(d))*H>6000)&(abs(d)>180)
    per=first(hit[:-2]&hit[1:-1]&hit[2:])
    med=(np.median(np.stack([d[2:],d[1:-1],d[:-2]]),axis=0))
    mm=first((abs(med)>180)&(np.arange(1,len(d)-1)*H>6000))
    mm=mm+1 if mm>=0 else -1
    back=1+np.where(hit[:-1]&~hit[1:])[0]
    assert (raw,per,mm,len(back))==observe(traj,H)
    return dict(raw=raw,persist=per,med=mm,direction=int(np.sign(d[raw])) if raw>=0 else 0,
        returns=len(back),return_edges=' '.join(map(str,back)),final=d[-1],peak=max(abs(d[1300:])),
        final_out=hit[-1]),d[1300:]
def audit(fn,lib,team,arm,setting,do_switch,meta=None):
    with np.load(fn,allow_pickle=False) as z:
        q=z['states']
        assert q.shape==(201,4,4) and np.isfinite(q).all() and np.array_equal(q[0],hist[1300])
        neon=team=='Neon'
        t=z['time' if neon else 'clock']
        dt=max(abs(t-np.arange(1300,1501)*H))
        assert dt<1.e-7
        if neon:
            assert z['cfg']==setting and z['arm']==arm and int(z['homothety_kicks'])==400
            assert z['guard_hits']==z['seg_guards'].sum()==meta.guard_hits==0 and not meta.escaped
            assert z['first_guard_seg']==-1 and meta.valid_end_seg==1500
            steps=int(z['seg_accept'].sum())
            assert steps==int(z['n_accept'])==meta.total_accept_steps and int(z['n_reject'])==z['seg_reject'].sum()
            if setting.startswith('rk8'):
                n=int(setting[4:-1])*1000
                assert int(z['fixed_steps_seg'])==n and np.all(z['seg_accept']==n)
                if do_switch:
                    m,w=meta.m_seg,meta.w_seg
                    assert abs(float(z['t_ramp_start'])-H*(1300+m-w/2))<1e-7 and abs(float(z['t_ramp_dur'])-H*w)<1e-7
                    assert all(abs(x*n-round(x*n))<1e-7 for x in (m-w/2,w))
        else:
            assert str(z['status'])=='ok' and not z['bad'] and np.array_equal(z['stats'][:,0],np.arange(1301,1501))
            steps=int(z['n'])*200
        a,d=clocks(q)
        vel=np.array([vcorr(lib,p,[float(i>0 and do_switch)]) for i,p in enumerate(q)])
        b,e=clocks(vel)
        s=dict(team=team,arm=arm,setting=setting,steps=steps,stop=1500,**a,physical=b['raw'],v_persist=b['persist'],v_med=b['med'],v_returns=b['returns'],peak_diff=max(abs(d-e)),t_err=dt,theta1=d[1],theta3=d[3],source=str(fn))
        if neon:
            assert [a[k]for k in ('raw','persist','med','direction','returns')]==[meta.first_cross_edge,meta.first_3consec_edge,meta.first_med3_edge,meta.cross_dir,meta.n_returns],s
            assert a['return_edges']==' '.join(map(str,json.loads(meta.return_edges)))
            assert [b[k] for k in ('raw','persist','med')]==[meta.first_cross_edge_phys,meta.first_3consec_edge_phys,meta.first_med3_edge_phys],s
            assert max(abs(a['final']-meta.outer_end_deg),abs(a['peak']-meta.peak_abs_dth_deg),abs(s['peak_diff']-meta.max_abs_dtheta_phys_minus_can_deg))<1e-6,(s,meta)
        elif meta is not None:
            assert all(s[k]==getattr(meta,k) for k in ['raw','persist','med','direction','returns']) and b['raw']==meta.velocity
            assert abs(a['final']-meta.final)<1e-7
        return s
def main():
    if not Path('src/flow.so').exists():build('flow')
    lib=libopen()
    rows=[]
    for i in (1,2):
        tab=pd.read_csv(N/f'p{i}_events.csv')
        assert len(tab)==len(list((N/f'p{i}_states').glob('*.npz')))==(46 if i==1 else 54)
        for r in tab.itertuples():
            fn=N/f'p{i}_states'/f'p{i}_1300_{r.arm}_{r.cfg}.npz'
            rows.append(audit(fn,lib,'Neon',r.arm,r.cfg,r.arm!='base',r))
    for r in pd.read_csv(C/'part2/events.csv').itertuples():
        prefix=next((a+'_' for a in ('plus','minus') if r.key.endswith(a)),'')
        fn=next(C.glob(f'part*/{prefix}{r.arm}_{r.n}.npz'))
        rows.append(audit(fn,lib,'Codex',r.key,str(r.n),r.arm!='base',r))
    tab=pd.DataFrame(rows)
    assert len(tab)==114 and tab.source.nunique()==114
    print(tab.groupby('team').agg({'arm':'size','returns':'sum','peak_diff':'max','t_err':'max'}))
    print(tab[tab.returns!=0].to_string(index=False))
    print('changes vs raw',[(f,(tab.raw!=tab[f]).sum()) for f in ['med','persist','physical','v_persist','v_med']])
    tab.to_csv('audit.csv',index=False)
    old=pd.read_csv('reference/stage10.csv')
    old=old[old.team=='Neon'].copy()
    old['tag']=old.source.map(lambda f:Path(f).stem)
    part=pd.read_csv(N/'p1_s10_sec41_erratum_audit.csv').merge(old,on='tag',validate='one_to_one')
    assert len(part)==42 and not part.any_event_change.any()
    assert (abs(part.max_abs_dtheta_deg-part.max_velocity_angle_diff_deg)<1.e-6).all()
    for j,k in [('raw','first_cross_can'),('velocity','first_cross_phys'),('persist','c3_can'),('med','med3_can'),('returns','ret_can'),('v_returns','ret_phys')]:
        assert (part[j]==part[k]).all()
    print(part.groupby('start').max_abs_dtheta_deg.agg(['size','max']))
    part[['start','tag','max_abs_dtheta_deg','max_velocity_angle_diff_deg','raw','velocity','any_event_change']].to_csv('angles.csv',index=False)
    res=[]
    for f in sorted(Path('reference').glob('*.npz'))+sorted(Path('extra').glob('*.npz')):
        key,num=f.stem.split('_')
        res.append(audit(f,lib,'post' if f.parent.name=='extra' else 'S10',key,num,True))
    more=pd.DataFrame(res)
    more.to_csv('extras.csv',index=False)
    print(more[['arm','setting','raw','peak','returns','final']].to_string(index=False))
if __name__=='__main__':main()
