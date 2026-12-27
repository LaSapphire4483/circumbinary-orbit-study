"""Run inside cross-review/. Adjacent directories are verified, unchanged Stage 10 snapshots."""
from postcheck import *
from extra import extras
import math, json, hashlib, csv
N=Path('../neon/data');C=Path('../codex')
settings.update(extras)
remap={'base':'base','no10_ramp1':'full','ramp10_m050':'full','probe_ramp002_m050':'w02','probe_ramp010_m050':'w10'}
for a in (0,25,50,75,100):
    remap[f'step_m{a:03}']='step'+str(a)
    remap[f'ramp05_m{a:03}']='ramp'+str(a)
for a in (494,497,503,506):
    remap[f'probe_step_m0{a}']='m'+str(a)
def paths():
    for root,fname,field,s in [('p1','p1_1360_events.csv','cfg_name',1360),('p2','p2_1300_events.csv','cfg',1300),('p2','p2_probe_events.csv','cfg',1300)]:
        for r in pd.read_csv(N/fname).to_dict('records'):
            arm=remap[r['arm']]
            if s==1300 and arm!='base':
                assert settings[arm]==(r['m_seg'],r['w_seg'])
            yield 'Neon',s,arm,str(r[field]),N/(root+'_states')/(r['tag']+'.npz'),r
    for path in [C/'part1',C/'part2',C/'sensitivity',Path('supplements')]:
        if not (path/'events.csv').exists(): continue
        for r in pd.read_csv(path/'events.csv').to_dict('records'):
            if path.name=='sensitivity' and r['n']<96000:continue
            a,n=r['arm'],r['n']
            yield 'post' if path.name=='supplements' else 'Codex',r['start'],a,str(n),path/f'{a}_{n}.npz',r
def number(z):
    return int(z[0]) if len(z) else -1
def observe(q):
    raw,d=outer(q)
    t=np.arange(len(q))*H
    flag=(np.abs(d)>180)&(t>6000)
    hits=np.flatnonzero(flag)
    assert raw==number(hits)
    med=pd.Series(d).rolling(3,center=True).median().values
    prs=number(np.flatnonzero(flag[:-2]&flag[1:-1]&flag[2:]))
    md=number(np.flatnonzero((abs(med)>180)&(t>6000)))
    returns=np.flatnonzero(flag[:-1]&~flag[1:])+1
    return dict(raw=raw,med=md,persist=prs,direction=int(np.sign(d[raw])) if raw>=0 else 0,
        returns=len(returns),return_edges=' '.join(map(str,returns)),final=d[-1]),d
def main():
    lib=libopen()
    history=archive(9)
    records=[];stats=[]
    for owner,s,arm,res,path,r in paths():
        with np.load(path,allow_pickle=False) as z:
            seg='seg_states' in z.files
            q=z['seg_states' if seg else 'states']
            t=z['seg_times' if seg else ('time' if owner=='Neon' else 'clock')]
            assert np.array_equal(q[0],history[s]) and np.isfinite(q).all(),path
            stop=s+len(q)-1
            te=np.abs(t-H*np.arange(s,stop+1)).max()
            assert te<1e-7
            assert stop==(r['valid_end_seg'] if owner=='Neon' else r['stop'])
            if owner=='Neon':
                assert int(z['guard_hits'])==r['guard_hits']==0 and int(z['first_guard_seg'])==r['first_guard_seg']==-1
                if s==1300:assert not r['escaped']
            else:assert r['bad']==int(z['bad'])==0 and r['status']==str(z['status'])=='ok'
            def restore(q):return np.concatenate((history[:s],q))
            x,d=observe(restore(q))
            vv=np.array([vcorr(lib,st,[removed(i,arm)]) for i,st in enumerate(q)])
            v,e=observe(restore(vv))
            maxdiff=abs(d-e).max()
            vnorm=np.linalg.norm((vv-q)[:,3,2:],axis=1).max()
            vcheck=abs(vv-z['phys_seg_states']).max() if seg else np.nan
            x.update(velocity=v['raw'],v_persist=v['persist'],v_returns=v['returns'])
            if owner=='Neon':
                checks=dict(raw='first_cross_edge',persist='first_3consec_edge',direction='cross_dir',returns='n_returns',velocity='first_cross_edge_phys',v_persist='first_3consec_edge_phys')
                assert json.loads(r['return_edges'])==[int(u) for u in x['return_edges'].split()]
                assert abs(x['final']-r['outer_end_deg'])<1e-6,(path,x['final'],r['outer_end_deg'])
                assert abs(maxdiff-r['max_abs_dtheta_phys_minus_can_deg'])<1e-6,(path,maxdiff,r['max_abs_dtheta_phys_minus_can_deg'])
                assert abs(vnorm-r['max_dv_edge_au_yr'])<1e-8
            else:
                checks={a:a for a in ['raw','persist','med','velocity','direction','returns']}
                assert abs(x['final']-r['final'])<1e-6
            for a,b in checks.items():
                assert x[a]==r[b],(path,a,x[a],r[b])
            ecc,sem=measures(q)
            records.append(dict(team=owner,start=s,arm=arm,setting=res,stop=stop,**x,max_abs_angle=abs(d[s:]).max(),max_velocity_angle_diff_deg=maxdiff,max_velocity_diff=vnorm,velocity_state_error=vcheck,
              edge_time_error_yr=te,max_edge_e=abs(ecc).max(),min_edge_e=abs(ecc).min(),first_leg_e=abs(ecc[1,0]),first_leg_angle=d[s+1],edge3_angle=d[s+3],edge3_e=abs(ecc[3,0]),guard=0,source=str(path)))
            for edge in [s,s+1,s+3,stop]+([x['raw']-1,x['raw']] if x['raw']>=0 else []):
                stats.append(dict(team=owner,start=s,arm=arm,setting=res,edge=edge,outer=d[edge],velocity=e[edge],a=sem[edge-s,0],ecc=abs(ecc[edge-s,0])))
    X=pd.DataFrame(records)
    assert not X.duplicated(['team','start','arm','setting']).any()
    X.to_csv('audit.csv',index=False)
    pd.DataFrame(stats).to_csv('edge_states.csv',index=False)
    common=X[(X.team=='Neon')&(~X.arm.isin(probes))]
    assert len(common)==42
    common[['start','arm','setting','stop','raw','med','persist','velocity','direction','return_edges','source']].to_csv('validated-table.csv',index=False)
    print(X.groupby(['team','start']).size())
    print('Returns, guards, nonmatching clocks',X.returns.sum(),X.guard.sum(),(X[['raw','persist','med','velocity','v_persist']].nunique(axis=1)!=1).sum())
    print('Max time residual',X.edge_time_error_yr.max(),'Max physical residual',X.velocity_state_error.max())
    for df in [common[common.start==1300],common[common.start==1360],X[(X.team=='Neon')&X.arm.isin(probes)]]:
        u=df.loc[df.max_velocity_angle_diff_deg.idxmax()]
        print('Max physical angular difference',u.arm,u.setting,u.max_velocity_angle_diff_deg)
if __name__=='__main__':main()
