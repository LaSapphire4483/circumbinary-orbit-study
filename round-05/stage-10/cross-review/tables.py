"""Compact comparisons, keeping censored events and original provenance."""
from audit import *
def delta(a,b,last):
    have_a=0<=a<=last
    have_b=0<=b<=last
    if have_a and have_b:return '=',a-b
    if have_a:return '<',a-last
    if have_b:return '>',last-b
    return '?',np.nan
def tables():
    x=pd.read_csv('audit.csv',dtype={'setting':str})
    main=['base','step0','step25','step50','step75','step100','ramp25','ramp50','ramp75','full']
    primary=x[(x.start==1300)&(x.team!='post')&x.arm.isin(main)]
    rules=[('step0','base'),('full','base'),('full','step0'),('step50','step0'),('full','step50'),
           ('ramp25','step25'),('ramp50','step50'),('ramp75','step75'),('full','ramp50')]
    pair=[]
    for (team,cfg),g in primary.groupby(['team','setting']):
        if len(g)!=10:continue
        z=g.set_index('arm')
        for arm,control in rules:
            for clock,offset in [('raw',0),('med',1),('persist',2),('velocity',0)]:
                a,b=z.loc[arm],z.loc[control]
                last=min(a.stop,b.stop)-offset
                relation,d=delta(a[clock],b[clock],last)
                pair.append(dict(team=team,setting=cfg,test=arm,control=control,clock=clock,cut=last,relation=relation,
                                 diff_edges=d,diff_years=d*H))
    p=pd.DataFrame(pair)
    assert len(p)==180
    p.to_csv('within_teams.csv',index=False)
    for sel,s in [('primary',primary),('1360',x[x.start==1360]),('probes',x[x.arm.isin(probes)|((x.arm=='step50')&(x.start==1300))])]:
        piv=s.pivot_table(index='arm',columns=['team','setting'],values='raw',aggfunc='first').replace({-1:'>1500'})
        piv.to_csv('events_'+sel+'.csv')
    high=primary[((primary.team=='Neon')&(primary.setting=='rk8_64k'))|((primary.team=='Codex')&(primary.setting=='64000'))]
    c=high[high.team=='Codex'].set_index('arm');n=high[high.team=='Neon'].set_index('arm')
    out=[]
    for arm in main:
        def get(d):return np.load(d.loc[arm,'source'])['states']
        q,z=get(c),get(n)
        def diff(leg):return np.linalg.norm(q[leg,3,:2]-z[leg,3,:2])
        u=np.linalg.norm(q[:,3,:2]-z[:,3,:2],axis=-1)
        ix=np.flatnonzero(u>1e-3)
        cmp,val=delta(n.loc[arm,'raw'],c.loc[arm,'raw'],1500)
        out.append(dict(arm=arm,codex=c.loc[arm,'raw'],neon=n.loc[arm,'raw'],relation=cmp,delta=val,dx1301_AU=diff(1),
                        dx1303_AU=diff(3),first_separation_above_1e_3_AU=int(ix[0])+1300 if len(ix) else -1,
                        coupled_mass_max_diff=np.abs(q[:,:3]-z[:,:3]).max(),
                        delta_outer1301_deg=n.loc[arm,'first_leg_angle']-c.loc[arm,'first_leg_angle'],
                        delta_e1301=n.loc[arm,'first_leg_e']-c.loc[arm,'first_leg_e']))
    t=pd.DataFrame(out)
    t.to_csv('methods_64k.csv',index=False)
    # Compare velocity kicks at the discrete switch, a different observable than max |theta_phys-theta_can|.
    nn=pd.read_csv(N/'p2_switch_jumps.csv');nc=pd.read_csv(C/'part2/switch.csv')
    nn['key']=nn.arm.map(remap);nc['key']=nc.arm
    w=nn.merge(nc,on='key')
    w['diff_dv']=w.dv_norm_au_yr-w.velocity_jump
    w['diff_dtheta']=w.dtheta_jump_deg-w.angle_jump
    w['diff_psi11']=w.psi11_pre_deg-w.psi11_start
    w[['key','cfg','n','dv_norm_au_yr','velocity_jump','diff_dv','diff_dtheta','diff_psi11']].to_csv('jump_check.csv',index=False)
    # Check summary from the separate short windows against the corresponding free branch.
    win=pd.read_csv(N/'p2_switch_window_summary.csv')
    win['key']=win.arm.map(remap)
    join=win.merge(primary[primary.team=='Neon'],left_on=['key','cfg'],right_on=['arm','setting'])
    assert len(join)==20 and join.guard_hits_sw.sum()==0
    join['window_minus_free_1301']=join.dth_can_1301_deg-join.first_leg_angle
    join['window_minus_free_1303']=join.dth_can_1303_deg-join.edge3_angle
    join[['key','cfg','dth_can_1301_deg','dth_can_1303_deg','window_minus_free_1301','window_minus_free_1303']].to_csv('window_check.csv',index=False)
    # Durations are reported separately as approximate exposure, with each team's own endpoint convention.
    a=pd.read_csv(N/'p1_1360_overlap_windows.csv');b=pd.read_csv(C/'part1/widths.csv')
    a=a[a.window.isin(['incl_cross','strict_pre'])].copy()
    a['arm']=a.arm.map(remap);a['team']='Neon'
    b['window']=b.window.map(dict(before='strict_pre',inclusive='incl_cross'))
    b['team']='Codex';b['pair']=b.pair.str.replace('-','_')
    a=a.rename(columns={'cfg_name':'setting','S_peak':'peak','seg_S_peak':'peak_edge','dur_S_gt1_days':'over_days','joint_occ_samples':'joint','active_dur_yr':'active_yr'})
    b=b.rename(columns={'n':'setting','over_total_days':'over_days','active_years':'active_yr'})
    overlap=pd.concat((a,b),ignore_index=True)
    overlap[['team','setting','arm','window','pair','peak','peak_edge','active_yr','over_days','joint']].to_csv('overlap.csv',index=False)
    print('Same fixed step count',t[['arm','codex','neon','relation','delta','dx1301_AU','first_separation_above_1e_3_AU']].to_string(index=False))
    print('Max switch discrepancies in norm of dv, angle jump, psi11',abs(w.diff_dv).max(),abs(w.diff_dtheta).max(),abs(w.diff_psi11).max())
    print('Max Neon short window vs long path, deg',abs(join.window_minus_free_1301).max(),abs(join.window_minus_free_1303).max())
    print('Max 11-12 threshold',overlap[(overlap.arm=='full')&(overlap.pair=='11_12')].peak.max())
if __name__=='__main__':tables()
