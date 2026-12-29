"""Match the Stage 16 A verdict to archived states and native replays scored after both seals."""
from common import *
import re
prior=L/'audit15'
def neon(name):return read(N16/f'data/{name}.csv').rename(columns={'n_steps_seg':'n'})
def old(name):return read(prior/f'{name}.csv')
stats=[]
def compare(label,a,b,keys,cols):
    left=a.set_index(keys).sort_index()
    right=b.set_index(keys).sort_index()
    assert left.index.is_unique and left.index.equals(right.index),(label,len(left),len(right),left.index.difference(right.index)[:2])
    for k1,k2 in cols.items():
        x=left[k1];y=right[k2]
        if x.dtype=='object' or y.dtype=='object':
            if (x==y).all():d=np.zeros(len(x))
            else:
                try:d=abs(x.astype(float)-y.astype(float))
                except:raise ValueError(label,k1,k2)
        else:d=abs(x.astype(float)-y.astype(float))
        stats.append(dict(table=label,field=k1,pairs=len(x),abs_max=np.max(d),bad=int(np.sum(d>1e-7))))
def check_A():
    keys=['team','arm','n','obs']
    v=old('B-cadence').query('arm in ["X","F"]')
    ca=neon('a1_cadence_summary')
    compare('A1',ca,v.query('width==0'),keys+['rate'],dict(first_pos='first',first_prev='first_before',last_exit='last',sign='sign',n_returns='returns',max_lower_days='lo_days',max_upper_days='hi_days',max_depth_deg='depth'))
    d=old('B-visits').query('rate==32000 and width==0')
    compare('A1.visits',neon('a1_all_transitions_32k').rename(columns={'visit_idx':'visit'}),d,keys+['visit'],
        dict(first_in='back',next_out='exit',n_inside_pts='points',lower_days='lower_days',upper_days='upper_days',depth_deg='depth'))
    smooth=neon('a1_smoothing');smooth['width']=smooth.win_pts.map({1:0,339:1,1697:5})
    compare('A1.means',smooth,v.query('rate==32000'),keys+['width'],dict(first_pos='first',last_exit='last',n_returns='returns',max_upper_days='hi_days',max_depth_deg='depth',raw_endpoint_drift_deg_per_yr='raw_window'))
    compare('A1.slopes',smooth.query('width==5'),v.query('rate==32000 and width==5'),keys,dict(boxcar_5P0_last_seg_slope_deg_per_yr='slope_last'))
    q0=old('B1-preregistered');ca2=neon('a2_pb1b_audit')
    compare('A2',ca2,q0,keys,dict(counts='counts',span='span',first_days='first_days',last_days_3rate_range='last_days',grid_gap='grid_gap',count_ok='count_ok',first_ok='first_ok',last_ok='last_ok',gap_ok='gap_ok'))
    vals=ca.query('rate in (8000,16000,32000)').pivot(index=keys,columns='rate',values='last_exit').sort_index()
    for z in [8000,16000,32000]:assert np.allclose(vals[z],ca2.set_index(keys).sort_index()[f'last_{z//1000}k'],atol=1e-9,rtol=0)
    q0['last_endpoint_days']=(abs(vals[32000]-vals[8000])*365.25*H).reindex(q0.set_index(keys).index).to_numpy()
    assert np.allclose(q0.set_index(keys).sort_index().last_endpoint_days,ca2.set_index(keys).sort_index().last_days_8k_to_32k,atol=1e-7,rtol=0)
    write('A-benchmarks',q0)
    x=old('post-late');y=neon('a3_post_late_verify')
    compare('A3.local',y,x,['team','n','obs','t'],dict(neon_indep_theta='theta',neon_indep_margin='margin',seen32k='seen32k'))
    w=x.query('team=="N" and n==128000 and obs=="velocity"').sort_values('t')
    inside=w.query('margin>=0');i=inside['index'].values
    assert len(inside)==5 and (np.diff(i)==1).all()
    print('five endpoints:',list(inside.t),inside.margin.max(),[j*H*365.25*24/128000 for j in (4,6)])
    write('A-local',w)
    events=old('post-events').query('team=="N" and arm=="X" and obs=="velocity" and n==128000')
    pos=np.rint((events.right.values-1422)*128000).astype(int)
    mask=np.zeros(256001,dtype=int);mask[pos]=1;outside=np.cumsum(mask)%2==1
    rr=neon('a3_offset_sweep')
    gt=[]
    for rate in (2000,8000,16000,32000):
        stride=128000//rate
        for shift in range(stride):
            jx=np.arange(shift,len(mask),stride)
            exits=jx[np.flatnonzero(np.diff(outside[jx].astype(int))==1)+1]
            count=np.isin(jx,np.rint((inside.t.values-1422)*128000).astype(int)).sum()
            gt.append(dict(rate=rate,shift_steps=shift,hits=count,detected=count>0,last=1422+exits[-1]/128000))
    gt=write('A-offsets',gt)
    compare('A3.offsets',rr,gt,['rate','shift_steps'],dict(detects_5hr_visit='detected',n_hits_in_5hr_visit='hits',last_reexit_on_1423='last'))
    shifts=read(C16/'offsets.csv').query('team=="N" and n==128000 and obs=="velocity" and arm=="X"').rename(columns={'k':'rate','offset':'shift_steps'})
    compare('A3.offsets_C',shifts,gt.query('rate>=8000'),['rate','shift_steps'],dict(hits='hits',last='last'))
    z=old('post-visits').query('arm=="X" and obs=="canonical" and back<=1423.046875 and exit>1423.046875')
    assert len(z)==4;write('A-two-days',z)
    compare('A3.X',neon('a3_everystep_x_summary').query('obs=="canonical"'),z,['team','n'],dict(x1423_046875_lower_days='lower_days',x1423_046875_upper_days='upper_days',x1423_046875_depth_deg='depth'))
    rr0=neon('a3_everystep_replay_verify')
    assert len(rr0)==12 and rr0.bitwise_all_32k_pts.all()and rr0.bitwise_end_edge.all()
    compare('A4.gaps',neon('a4_yd_separation_audit'),old('B-separation').query('arm in ["Y","D"]'),['arm','obs','left','right','basis','rate'],dict(init_deg='init',end_deg='end',peak_deg='peak',peak_at='at',rms_deg='rms',over1='over1',over5='over5',over10='over10',over90='over90'))
    wide=old('B-cadence').query('arm in ["Y","D"] and rate==256 and width==0')
    compare('A4.peaks',neon('a4_yd_peaks_audit'),wide,keys,dict(dense256_peak_abs_deg='peak_deg',dense256_peak_at='peak_t',end_1900_deg='end_deg'))
    for lang in ['en','zh']:
        folder=N16/'corrections';a=(folder/f'stage15_corrections.{lang}.md').read_text()
        links=re.findall(r'\]\(([^)]+)\)',a)
        print(lang,'local corrections links',len(links),'missing',[x for x in links if not (folder/x.split('#')[0]).exists()])
    z=write('A-residuals',stats);print(len(z),'max residual',z.abs_max.max());print(z[z.bad>0].to_string(index=False))
if __name__=='__main__':check_A()
