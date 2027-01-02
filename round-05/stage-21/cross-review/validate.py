"""Verify the remaining independently computed derived tables and the decisions about eligibility."""
from raw import *
from decimal import Decimal
def readN(k):return read(N/'data'/(k+'.csv'))
a=read('B_raw.csv').query("team=='N' and n==128000").set_index(['id','arm','window','frame'])
d=read('B_derivatives.csv').set_index(['id','window','metric','measure','x'])
r=read('B_response.csv').set_index(['id','window','metric'])
h=read('B_time.csv').set_index(['id','window','metric','contrast'])
j=read('B_phase.csv').set_index(['id','frame','window','metric'])
v=read('B_sensitivity.csv').set_index(['id','frame','window','metric','paired'])
pair=read('B_pairs.csv').query("frame=='carry'").set_index(['id','arm','window'])
def comp(label,given,new,eligible=True):
    audits.append(dict(table=label,where=labelid,original=given,independent=new,absdiff=abs(new-given),scaled=abs(new-given)/(1+abs(new)),eligible=eligible))
audits=[]
for q in readN('b1_strength_slopes').itertuples():
    labelid=f'{q.id}_{q.window}_{q.interval}'
    for k in ['q','ln_a1','ln_b1','rho','G_D']:comp('slope',getattr(q,'slope_'+k+'_128k'),d.loc[q.id,q.window,k,'slope',q.lam_L].N128)
for q in readN('b1_endpoint_residuals').itertuples():
    labelid=f'{q.id}_{q.window}_{q.arm}'
    for k in ['q','ln_a1','ln_b1','rho']:comp('chord',getattr(q,'resid_'+k+'_128k'),d.loc[q.id,q.window,k,'chord',q.lam].N128)
for q in readN('b1_curvature_decomp').itertuples():
    labelid=f'{q.id}_{q.window}'
    for k in ['q','ln_a1','ln_b1','rho']:
        for key,x in [('025',.25),('050',.5),('075',.75)]:
            comp('second',getattr(q,'d2_'+k+'_'+key),d.loc[q.id,q.window,k,'d2',x].N128)
        comp('midpoint',getattr(q,'C_'+k),r.loc[q.id,q.window,'C_'+k].N128)
    comp('length',q.dC_len,r.loc[q.id,q.window,'X'].N128)
    comp('log',q.dC_log,r.loc[q.id,q.window,'Y'].N128)
for q in readN('b1_timing_interaction').itertuples():
    labelid=f'{q.id}_{q.window}_{q.metric}'
    for u,t in zip(['E_early','E_late','E_full','interaction_I','full_minus_late','full_minus_early'],['early','late','full','I','full_minus_late','full_minus_early']):
        comp('timing',getattr(q,u),h.loc[q.id,q.window,q.metric,t].N128)
br=read('B_brackets.csv');bs=readN('b1_rho002_brackets')
assert len(bs)==48 and bs.kind.eq('strict_bracket').all()
for q in bs.itertuples():
    f=br[(br.id==q.id)&(br.window==q.window)&(br.lo==q.lam_L)&(br.hi==q.lam_R)]
    assert len(f)==1 and f.cross_all.all() and f.resolved.all()
assert br.query('window in @four').cross_all.sum()==24
for q in readN('b2_phase_shifts_and_curvature').itertuples():
    labelid=f'{q.id}_{q.window}'
    if q.id=='j1_w-':continue
    for frame,pre in [('carry',''),('fixed','ctrl_')]:
        for k in ['q0','q05','q1','rho0','rho05','rho1','dq','Cq','drho']:
            comp('phase',getattr(q,pre+k),j.loc[q.id,frame,q.window,k].N128)
        if not q.id.endswith('ref'):
            for k in ['dq','Cq']:comp('versus_zero',getattr(q,pre+k+'_minus_ref'),v.loc[q.id,frame,q.window,k,'baseline'].N128)
for q in readN('b2_matched_phi10_pairs').itertuples():
    labelid=f'{q.id_mL}_{q.id_w}_{q.window}'
    if q.id_w=='j1_w-':
        comp('ineligible_rho1',q.rho1_mL_minus_w,a.loc[q.id_mL,'r32',q.window,'carry'].rho-a.loc[q.id_w,'r32',q.window,'carry'].rho,False)
        continue
    for k in ['dq','Cq','rho1','ctrl_dq']:
        comp('matched',getattr(q,k+'_mL_minus_w'),v.loc[q.id_mL,'fixed'if k.startswith('ctrl_')else 'carry',q.window,k.replace('ctrl_',''),'same_phi'].N128)
for q in readN('b_metrics_all').itertuples():
    if q.id=='j1_w-' and q.arm=='r00':assert not q.qualified_common;continue
    m=pair.loc[q.id,q.arm,q.window]
    assert q.qualified_common==m.N_valid
    labelid=f'{q.id}_{q.window}_{q.arm}_{q.n}'
    comp('stepD',q.grid_D_rel,m.N_grid,q.qualified_common)
z=save('B_derived_audit',audits);print(z.groupby('table').scaled.agg(['size','max']).to_string())
rep=list(csv.DictReader((N/'data/report_numeric_audit.csv').open()))
for b in rep:
    x=Decimal(b['printed']);y=Decimal(b['raw']);err=abs(x-y)/Decimal(1).scaleb(x.as_tuple().exponent)
    assert err<=Decimal('.50001'),b
print('report indexed values with matching rounding',len(rep))
for b in readN('report_link_audit').itertuples():
    f=N/b.file;to=(f.parent/b.target).resolve()
    assert b.target in f.read_text().splitlines()[b.line-1] and (to if to.is_relative_to(N)else R/to.relative_to(N.parents[2])).exists()
print('indexed links verified',len(readN('report_link_audit')))
