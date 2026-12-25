"""Verify protocol, measurements, conditional tests and show the full comparison."""
from pathlib import Path
import numpy as np, pandas as pd, hashlib
assert hashlib.sha256(Path('seal.txt').read_bytes()).hexdigest()=='b4152835769a00e51e60cf4968f566b4a0aea87f1324d09573e864fe8fd0e774'
for l in Path('seal.txt').read_text().splitlines()[2:]:
    digest,f=l.split()
    assert hashlib.sha256(Path(f).read_bytes()).hexdigest()==digest
m=pd.read_csv('outputs/matches.csv');r=pd.read_csv('outputs/rates.csv')
assert len(m)==32 and len(r)==64 and m.ok.all()
M=m.merge(r[r.method=='IAS15'],on='name',validate='1:1')
assert (r.groupby('name').size()==2).all()
a=[]
for (e,mode,pts),q in M.groupby(['e','mode','points']):
    v=q.sort_values('seed')
    row=dict(e=e,mode=mode,points=pts)
    for k in ['vx','x','vy','Jacobi_energy','g','e_long','ag_long']:row[k+'_gap']=abs(np.diff(v[k]))[0]
    row['max_residual']=q.res.max()
    a.append(row)
t=pd.DataFrame(a)
t.to_csv('outputs/contrast.csv',index=False)
print(t[t.points==801].to_string(index=False))
dia=r.pivot(index='name',columns='method',values='g')
assert (t[t['mode'].eq('original')&t.e.eq(.225)].vx_gap>.1).all()
assert (t[t['mode'].eq('original')&t.e.eq(.225)].g_gap>.04).all()
assert (t[t['mode'].eq('original')&t.e.eq(.175)].vx_gap<.01).all()
assert (t[t['mode'].eq('both')].vx_gap<.01).all()
assert m.res.max()<1e-7 and (dia.WHFast-dia.IAS15).abs().max()<.001 and r.half_difference.max()<.003 and r.J_rel.max()<1e-5
print('A1 and A2 numerical criteria met')
print('Maximum residual, cross-integrator gap, half gap, J range')
print(m.res.max(), (dia.WHFast-dia.IAS15).abs().max(), r.half_difference.max(),r.J_rel.max())
print('Max state-coordinate difference on doubling sample count')
print(abs(m[m.points.eq(801)].set_index(['mode','seed','e'])[['x','vx','vy']]-m[m.points.eq(401)].set_index(['mode','seed','e'])[['x','vx','vy']]).max())
for i in r.itertuples():
 z=np.load('outputs/tracks/'+i.name+'_'+i.method+'.npz',allow_pickle=False)
 assert len(z['t'])==3600 and np.all(np.isfinite(z['J']))
