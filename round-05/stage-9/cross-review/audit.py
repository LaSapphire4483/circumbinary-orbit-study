"""Stage 9 audit. Uses only phase 1, 6 and 9 in the disclosed V1 system."""
import os,sys
from pathlib import Path
here=Path(__file__).resolve().parent
N=here.parent/'neon'/'data'
os.chdir(here.parent/'codex')
sys.path.insert(0,'src')
from common import H,np,pd,archive,outer,measures

def read(f):
    return pd.read_csv(f,float_precision='round_trip')
def eq(x,y,tol=1e-7):
    np.testing.assert_allclose(x,y,atol=tol,rtol=0,equal_nan=True)
def first(mask):
    candidates=np.flatnonzero(mask)
    return int(candidates[0]) if candidates.size else -1
def clock(k):
    return k*H if k>=0 else np.nan
def take(df,**kw):
    for k,x in kw.items():df=df[df[k]==x]
    assert len(df)==1,kw
    return df.iloc[0]
def runs(mask):
    transition=np.diff(np.r_[0,mask,0])
    return list(zip(np.flatnonzero(transition>0),np.flatnonzero(transition<0)-1))
def score(arc,start,part):
    assert np.array_equal(arc[start],part[0])
    whole=np.concatenate([arc[:start],part])
    edge,d=outer(whole)
    active=np.arange(len(d))*H>=6000
    beyond=(np.abs(d)>180)&active
    md=pd.Series(d).rolling(3,center=True,min_periods=1).median().to_numpy()
    triple=first(beyond[2:]&beyond[1:-1]&beyond[:-2])
    windows=runs(beyond)
    final_run=windows[-1][0] if beyond[-1] else -1
    return dict(terminal_excursion=final_run,terminal_sign=int(np.sign(d[-1])) if beyond[-1] else 0,raw=edge,med3=first((abs(md)>180)&active),triple=triple,
        direction=int(np.sign(d[edge])) if edge>=0 else 0,
        returns=int(sum(beyond[:-1]&~beyond[1:])),valid=len(d)-1,
        final=d[-1],offset1385=d[1385] if len(d)>1385 else np.nan,
        e_edge_max=np.max(np.abs(measures(part)[0][:,0])),
        gap=np.max(abs(arc[start:len(d)]-part))),d

ref={ph:archive(ph) for ph in (1,6,9)}

def short():
    table=read(N/'p1_last4_branches.csv')
    old=read(N/'p1_old_vs_new_baseline.csv')
    table=pd.concat([table,old[old.win_kind=='old']])
    ours=read('part1/angles.csv')
    rows=[]
    for r in table.itertuples():
        ph,arm,w,cfg=r.phase,r.arm,r.win_kind,r.cfg_name
        file=N/'p1_states'/f'p1_p{ph:02d}_{w}_{arm}_{cfg}.npz'
        if file.exists():
            with np.load(file) as z:
                s,end=r.seg_start,r.seg_end
                eq(z['seg_times'],np.arange(s,end+1)*H)
                v,d=score(ref[ph],s,z['seg_states'])
                eq([v['raw'],v['final'],v['direction'],v['returns'],d[s],v['valid']],
                   [r.first_cross_edge,r.outer_end_deg,r.cross_dir,r.n_returns,r.outer_start_deg,end])
                eq(np.diff(z['trace_psi11_turns'][[0,-1]])[0],r.turns_11)
                assert not int(z['guard_hits'])
        t=take(ours,phase=ph,arm={'no11':'switch','half11':'half'}.get(arm,arm),
               window='prior' if w=='old' else 'last',n=32000)
        assert t.hit==r.first_cross_edge
        rows.append(dict(phase=ph,window=w,arm=arm,cfg=cfg,from_state=file.exists(),start=r.seg_start,
            end=r.seg_end,neon_hit=r.first_cross_edge,codex_hit=t.hit,neon_angle=r.outer_end_deg,codex_angle=t.final,
            abs_deg=abs(r.outer_end_deg-t.final),neon_turns=r.turns_11,codex_turns=t.turns11,
            abs_turns=abs(r.turns_11-t.turns11)))
    x=pd.DataFrame(rows)
    assert len(x)==66 and x.from_state.sum()==33
    assert len(x[x.window=='new'].groupby(['phase','arm']))==15
    x.to_csv(here/'short.csv',index=False)
    print('Short windows matched. Rows, archives:',len(x),x.from_state.sum())
    print(x.groupby(['window','cfg'])[['abs_deg','abs_turns']].max())

def long():
    rows=[]
    tr=[]
    events=[]
    def persist(s,who,setup,arm,v,d):
        rows.append(dict(start=s,team=who,setting=setup,arm=arm,**v))
        if s==1230 and arm in ['N','Nr','B']:
            for a,b in runs((abs(d)>180)&(np.arange(len(d))*H>=6000)):
                events.append(dict(team=who,setting=setup,arm=arm,begin=a,last=b,edges=b-a+1,
                    initial_deg=d[a],last_deg=d[b],through1500=b==1500))
            for i in range(1330,1501):
                tr.append(dict(team=who,setting=setup,arm=arm,edge=i,deg=d[i],beyond=abs(d[i])>180))
    for r in read(N/'p2_all_runs.csv').itertuples():
        with np.load(N/'p2_states'/(r.tag+'.npz')) as z:
            q=z['states']
            s=int(z['start_edge'])
            assert r.start_edge==s and len(q)==1501-s
            ok=np.isfinite(q).all(axis=(1,2))
            assert np.array_equal(ok,np.arange(s,1501)<=r.valid_end_seg)
            eq(z['time'][:sum(ok)],H*np.arange(s,r.valid_end_seg+1))
            assert int(z['first_guard_seg'])==r.first_guard_seg
            assert int(z['guard_hits'])==r.guard_hits
            v,d=score(ref[9],s,q[ok])
            eq([v['raw'],clock(v['raw']),clock(v['med3']),v['direction'],v['returns'],v['offset1385'],
                v['e_edge_max'],v['gap'],clock(v['valid'])],
               [r.seg_unlock,r.t_unlock_seg,r.t_unlock_med3,r.cross_dir,r.n_returns,r.outer_at_1385_deg,
                r.e_max_post,r.arch_base_max_diff,r.t_valid_end])
            assert (0<=v['raw']<=1385)==r.crossed_by_1385
            arm={'base':'B','no10':'N','half11':'T','no10_half11':'D'}.get(r.arm,r.arm)
            persist(s,'Neon',r.rtag,arm+('r' if r.mode=='ramp1' else ''),v,d)
    for (s,n),g in read('part2/events.csv').groupby(['start','n']):
        with np.load(f'part2/s{s}_{n}.npz') as z:
            for r in g.itertuples():
                j=list(z['arms']).index(r.arm)
                assert z['last'][j]==r.stop and z['bad'][j]==r.fail
                q=z['states'][:r.stop-s+1,[0,1,2,j+3]]
                v,d=score(ref[9],s,q)
                eq([v['raw'],v['triple'],v['returns'],v['offset1385'],v['final'],clock(v['valid'])],
                   [r.hit,r.persist,r.returns,r.offset1385,r.end_offset,r.cut])
                persist(s,'Codex',str(n),r.arm,v,d)
    x=pd.DataFrame(rows)
    assert len(x)==128
    x.to_csv(here/'edges.csv',index=False)
    pd.DataFrame(tr).to_csv(here/'early.csv',index=False)
    pd.DataFrame(events).to_csv(here/'excursions.csv',index=False)
    print('Long branches by team and guard')
    print(x.groupby(['team',x.valid<1500]).size())
    return x

def compare(x):
    r=[]
    interactions=[]
    for (s,who,setting),g in x.groupby(['start','team','setting'],sort=False):
        a=g.set_index('arm')
        for name in ['raw','med3','triple']:
            b,n,nr=a.loc[['B','N','Nr'],name]
            assert min(b,n,nr)>=0
            r.append(dict(start=s,team=who,setting=setting,clock=name,B=b,N=n,Nr=nr,
                abrupt_yr=(n-b)*H,ramp_yr=(nr-b)*H,ramp_minus_abrupt_yr=(nr-n)*H))
        for suffix in ['','r']:
            arms=['B','N'+suffix,'T'+suffix,'D'+suffix]
            if not set(arms).issubset(a.index):continue
            core=a.loc[arms]
            stop=core.valid.min()
            raw=core.raw.to_numpy()
            seen=(raw>=0)&(raw<=stop)
            restricted=(np.where(seen,raw,stop)@[1,-1,-1,1])*H
            signs=set(np.array([1,-1,-1,1])[~seen].tolist())
            kind='observed' if not signs else 'lower' if signs=={1} else 'upper' if signs=={-1} else 'unknown'
            if not suffix:
                if who=='Neon':
                    p=take(read(N/'p2_interaction_by_start.csv'),start_edge=s,rtag=setting)
                    eq(restricted,p.I_rtl)
                    assert kind=={'lower_bound':'lower','exact':'observed'}[p.I_actual_status]
                else:
                    p=take(read('part2/interaction.csv'),start=s,n=int(setting),mode='raw',protocol='step')
                    eq(restricted,p.restricted)
                    assert kind==p.kind
            interactions.append(dict(start=s,team=who,setting=setting,mode='ramp' if suffix else 'step',
                    **dict(zip('BNTD',raw)),cut=stop,kind=kind,I_restricted_yr=restricted))
    table=pd.DataFrame(r).sort_values(['clock','start','team','setting'],ascending=[True,True,False,True])
    table.to_csv(here/'timing.csv',index=False)
    print(table[table.clock=='raw'].round(2).to_string(index=False))
    i=pd.DataFrame(interactions)
    i.to_csv(here/'interaction.csv',index=False)
    print(i.groupby(['mode','team','kind']).I_restricted_yr.agg(['min','max','size']))

def dense(x):
    rows=[]
    for r in read(N/'p2_overlap_audit.csv').itertuples():
        with np.load(N/'p2_states'/('dense_'+r.label+'.npz')) as z:
            eq(float(z['t_loss']),clock(r.seg_loss))
            hann=first(np.abs(z['hann_dth'])>180)
            eq(z['hann_t'][hann] if hann>=0 else np.nan,r.hann_t_unlock)
        arm={'base':'B','no10':'N','no10_ramp1':'Nr','no10_half11':'D','half11':'T','no11':'off11'}[r.label.split('_',1)[1]]
        main=take(x,start=r.start_edge,team='Neon',setting='tol13',arm=arm) if arm!='off11' else None
        rows.append(dict(label=r.label,main_edge=main.raw if main is not None else None,
            main_med3=main.med3 if main is not None else None,dense_edge=r.seg_loss,hann_year=r.hann_t_unlock,
            diff_edges=r.seg_loss-main.raw if main is not None and min(r.seg_loss,main.raw)>=0 else np.nan,
            dt_days=r.dt_eval_days,s10=r.S1011_ret_pre_max,s12=r.S1112_ret_pre_max))
    y=pd.DataFrame(rows)
    print(y.round(3).to_string(index=False))
    y.to_csv(here/'diagnostics.csv',index=False)
if __name__=='__main__':
    short()
    x=long()
    compare(x)
    dense(x)
