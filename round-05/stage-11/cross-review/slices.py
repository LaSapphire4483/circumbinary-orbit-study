"""Summarize the timing controls, independent shape tests and audited replays."""
from contrast import *
def main():
    tab=pd.read_csv('audit.csv',dtype={'setting':str});extras=pd.read_csv('extras.csv',dtype={'setting':str})
    def read(a,n,df=tab):
        s=df[(df.arm==a)&(df.setting==str(n))]
        return None if len(s)==0 else s.iloc[0]
    rows=[];brackets=[]
    for p in pd.read_csv(N/'p2_switch_diagnostics.csv').sort_values(['w_seg','m_seg']).itertuples():
        a=p.arm
        d=dict(arm=a,m=p.m_seg,w=p.w_seg,days_from_middle=p.dt_from_m050_days)
        for k in (96,128,160):
            r=read(a,f'rk8_{k}k')
            if r is None:
                assert getattr(p,f'T_rk8_{k}k')==-999
                continue
            d['N'+str(k)]=r.raw
            assert d['N'+str(k)]==getattr(p,f'T_rk8_{k}k')
            if k==128:
                for j,u in [(1,p.dth_1301_deg),(3,p.dth_1303_deg)]:
                    assert abs(getattr(r,'theta'+str(j))-u)<1.e-7
            if a.startswith('bisect'):
                q=get(r.source)
                brackets.append(dict(m=p.m_seg,team='Neon',n=k,raw=r.raw,theta1385=q['d'][85],theta1386=q['d'][86],peak=r.peak,final=r.final))
            code={'bisect_m5025625':'left','bisect_m5026250':'right','scan_m4970':'m497' if k==96 else 'early','scan_m4980':'early2'}.get(a)
            if not code:continue
            r=read(code,k*1000,extras)
            if r is None:continue
            d['C'+str(k)]=r.raw
            if a.startswith('bisect'):
                q=get(r.source)
                brackets.append(dict(m=p.m_seg,team='Codex post',n=k,raw=r.raw,theta1385=q['d'][85],theta1386=q['d'][86],peak=r.peak,final=r.final))
        d['repeat']=d['N96']==d['N128']
        assert d['repeat']==(p.status_96_128!='unresolved_split')
        rows.append(d)
    x=pd.DataFrame(rows)
    for col in ['N160','C96','C128']:
        if col in x:x[col]=x[col].astype('Int64')
    x.to_csv('timing.csv',index=False)
    print(x[x.arm.str.match('bisect|scan_m49[78]0')].to_string(index=False))
    b=pd.DataFrame(brackets)
    print(b.to_string(index=False))
    b.to_csv('hours.csv',index=False)
    grid=x[x.arm.str.match('scan|hold')]
    assert len(grid)==17 and grid.repeat.sum()==15
    rows=[]
    for n in [48000,96000]:
        for s,eps in [('minus',-.30),('cos',0.),('plus',.30)]:
            q,b,h=[read(a,n) for a in ('q'+s,'base','h'+s)]
            rows.append(dict(steps=n,epsilon=eps,quarter=q.raw,base=b.raw,half=h.raw,gap=h.raw-q.raw,gap_yr=(h.raw-q.raw)*H,delta_q=q.raw-b.raw,delta_h=h.raw-b.raw))
    pd.DataFrame(rows).to_csv('shapes.csv',index=False)
    rows=[]
    for a,b in [('ramp050_m025','ramp25'),('ramp010_m050','w10')]:
        for r in tab[tab.arm==a].itertuples():
            st=read('step_m025',r.setting)
            bs=read('base',r.setting)
            ref=read(b,r.setting[4:-1]+'000',extras) if r.setting.startswith('rk8_') else None
            rows.append(dict(arm=a,setting=r.setting,Neon_T=r.raw,steps=r.steps,peak=r.peak,returns=r.return_edges,
                step025=st.raw if st is not None and b=='ramp25' else None,baseline=bs.raw if bs is not None else None,
                Codex_S10_T=ref.raw if ref is not None else None,Codex_peak=ref.peak if ref is not None else None))
    y=pd.DataFrame(rows)
    for c in ['step025','baseline','Codex_S10_T']:y[c]=y[c].astype('Int64')
    y.to_csv('disputes.csv',index=False)
    print(extras[extras.team=='post'][['arm','setting','raw','peak','final']].to_string(index=False))
if __name__=='__main__':main()
