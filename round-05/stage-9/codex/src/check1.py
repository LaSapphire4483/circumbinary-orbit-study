from common import *
x=pd.read_csv('part1/angles.csv'); y=pd.read_csv('part1/reference.csv')
y['window']=y.window.replace('published','prior')
keys=['phase','window','arm']
z=x.merge(y[y.n==64000][keys+['turns11','outer_hit','outer_end']].rename(columns={'turns11':'old_turns'}),on=keys,validate='m:1')
assert len(z)==36
z['match']=z.hit==z.outer_hit
z['turn_err']=abs(z.turns11-z.old_turns)
z['end_err']=abs(z.final-z.outer_end)
z.to_csv('part1/compare.csv',index=False)
r=z.groupby(keys)[['turns11','final']].agg(lambda v:np.ptp(v))
print(z.groupby('n')[['turn_err','end_err','dE','dL','end_gap']].max().to_string())
print('interresolution maxima',r.max().to_dict())
print('hit match',sum(z.match),'velocity match',sum(z.vhit==z.hit),'max switch speed',z.switch_dv.max(),'velocity end shift',abs(z.vfinal-z.final).max())
assert z.match.all() and z.turn_err.max()<.05 and z.end_err.max()<2
assert r.turns11.max()<.05 and r.final.max()<2
assert z[['dE','dL']].values.max()<1e-8 and z[['step10','step11','step12']].values.max()<np.pi/2
for k in z.itertuples():
    loss=k.window=='last' and (k.arm=='base' or (k.arm=='no10' and k.phase==1))
    assert k.hit==(k.end if loss else -1)
    if k.phase==1 and k.arm=='base':
        assert abs(k.turns11)<.5 if k.window=='last' else abs(k.turns11)>1
