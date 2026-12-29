"""Reconcile inclusion of first point and effective end dates. Original files remain sealed."""
from common import *
t=read(Q/'clocks.csv').query('team=="N" and clock=="persist3"')
r=read(Q/'edges.csv').query('team=="N"')
f=read(N17/'data/b1_events.csv').query('clock=="persist3"')
rec=[]
for row in t.itertuples():
    v=f.loc[f.job_id==row.id].iloc[0];s=r.loc[r.id==row.id].set_index('t')
    assert row.cut==v.valid_last_seg==1898 and row.end==s.loc[1898,'can'] and abs(s.loc[1900,'can']-v.final_deg)<1e-8
    assert row.at==v.peak_seg and abs(row.peak-v.peak_abs_deg)<1e-8
    rec.append(dict(id=row.id,cut=row.cut,at_1898=row.end,at_1900=s.loc[1900,'can'],reported=v.final_deg,error=v.final_deg-row.end))
p=write('persist3_alignment',rec);print('persist3',len(p),min(abs(p.error)),max(abs(p.error)),max(abs(p.reported-p.at_1900)))
a=read(Q/'contrasts_by_edge.csv').query('effect!="solver" and fixed=="N"')
out=[]
for x in read(N17/'data/b1_contrasts.csv').itertuples():
    ef='source' if x.fixed_factor.startswith('grid') else 'grid'
    name=x.fixed_factor.split('_')[1]
    y=a[(a.seed==x.seed)&(a.epoch==x.start_seg)&(a.other==name)&(a.effect==ef)&a.t.between(x.w_start,x.w_end)]
    assert len(y)==1+x.w_end-x.w_start
    for k,v in [('angle',x.rms_dth_can_edge_deg),('d',x.rms_d4_edge)]:
        vals=y[k].to_numpy()
        out.append(dict(seed=x.seed,epoch=x.start_seg,effect=ef,other=name,window=x.window,field=k,closed=rms(vals),right=rms(vals[1:]),reported=v,closed_delta=rms(vals)-v,right_delta=rms(vals[1:])-v))
w=write('window_alignment',out);print(w.groupby('field').agg({'closed_delta':lambda a:abs(a).max(),'right_delta':lambda a:abs(a).max()}))
assert abs(w.right_delta).max()<1e-8
z=read(Q/'contrasts.csv').query('window=="full"')
print(z.groupby(['seed','epoch','effect'])[['can','can256','velocity','vel256']].max().to_string())
print(z.query('effect=="source"').groupby(['seed','epoch']).agg({'can':['min','max'],'at':['min','max'],'over10':['min','max']}))
x=read(Q/'squares.csv');print(x.groupby(['kind','epoch']).agg({'I':lambda b:abs(b).max(),'cancel1':'max','cancel2':'max'}))
w=read(Q/'response.csv').query('t==1740')
print(w.groupby(['team','seed','eps'])[['S','sigma1','G','A','mid','res','cancellation']].agg(['min','max']).round(7).to_string())
a=w[w.eps==1.e-7].reset_index(drop=True);b=w[w.eps==1.e-8].reset_index(drop=True)
assert a[['team','seed','source','n']].equals(b[['team','seed','source','n']])
x=a[['team','seed','source','n']].copy()
for k in ['S','G','sigma1','sigma4','det']:x[k]=a[k]/b[k]
print(write('size_test',x).groupby(['team','seed']).agg({'det':['min','max'],'sigma4':['min','max'],'G':['min','max']}))
