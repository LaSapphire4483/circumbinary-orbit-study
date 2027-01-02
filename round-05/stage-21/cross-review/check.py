"""Read only. Assert the bilingual summary and principal decisions against the review tables."""
import re
from pathlib import Path
import pandas as pd
import numpy as np

def read(name):
    return pd.read_csv(name + '.csv',float_precision='round_trip')

texts = [Path('review.'+l+'.md').read_text() for l in ('zh','en')]
for t in texts+[Path('README.md').read_text()]:
    for k in re.findall(r'\]\(([^)]+)\)',t):
        assert Path(k).is_file() and Path(k).stat().st_size,k
for lang in ['zh','en']:
    assert Path('comparison.'+lang+'.png').read_bytes()[:8]==b'\x89PNG\r\n\x1a\n'
assert len(read('inventory'))==397
seals=read('seals')
assert sorted(zip(seals.declared,seals.verified))==[(4,4),(4,4),(33,31),(192,192),(203,203)]
assert len(read('A_budget'))==736 and len(read('A_numeric'))==800
assert len(read('A_tables'))==472 and read('A_tables').rounded.all()
assert read('A_links').exists.all()
assert (~read('A_prose').match).sum()==8
four=['1730','1740','late','full']
for team,a in read('A_sign').groupby('team'):
    main=a[a.window.isin(four)]
    edges=a[~a.window.isin(['1720','late','full'])]
    assert (len(main),len(edges),main.both.sum(),edges.both.sum())==(16,80,10,30)
    for g,m in [(main,2),(edges,12)]:
        assert g.opposite0.all() and g.opposite1.all()
        assert (g[['cancel0','cancel1']]<99.9).sum().sum()==m
    pct=a.query("center==0 and window=='1740'").cancel1.item()
    assert all(f'{pct:.6f}%' in t for t in texts)
assert len(read('B_quality'))==272
assert len(read('B_projection'))==1072 and not read('B_projection').flip.any()
assert len(read('posthoc_native'))==18 and not read('posthoc_native').changed.any()
assert len(read('posthoc_guard_control'))==10 and not read('posthoc_guard_control').bits_different.any()
d=read('B_derived_audit')
assert len(d)==3028 and (~d.eligible).sum()==20 and d.scaled.max()<6.64e-13
m=read('B_pairs')
for w in four:
    z=m.query("frame=='carry' and window==@w")
    assert z.status.value_counts().to_dict()==dict(ok=65,invalid=2,censored=1)
    assert set(z[z.status!='ok'].id)=={'j1_w-'}
    u=z[z.status=='ok']
    assert u.same_class.all() and u.C_valid.all() and u.N_valid.all()
    if w not in ('1740','late'):continue
    assert u.diff_q.abs().max()<4.55e-7 and u.diff_rho.abs().max()<1.90e-7 and u.rel_G.abs().max()<7.78e-5
    refs=u[u.id.str.endswith('_ref') & u.arm.str.startswith('r')]
    assert len(refs)==28
    for v in 'CN':
        assert refs[v+'_dev'].max()<=.496
        assert (refs[v+'_length_sq']/refs[v+'_rho']**2).min()>.9943
    d0=read('B_direction')
    dirs=d0[(d0.window==w)&(~d0.id.str.endswith('ref'))]
    assert len(dirs)==33 and dirs.flip.sum()==(4 if w=='1740' else 5) and not dirs.disagree.any()
late=m[m.window=='late']
for key,frame in [('j1_ref','carry'),('j3_ref','carry'),('j3_mS-','carry'),('j3_mS-','fixed')]:
    a=late[(late.id==key)&(late.frame==frame)&late.arm.str.startswith('r')].sort_values('arm')
    for team in 'CN':
        line='|'.join(f'{x*100:.3f}'+('%' if len(a)==3 else '') for x in a[team+'_rho'])
        assert all(line in t for t in texts),line
s=read('B_phase')
for w in ['1740','late']:
    d1=s.query("window==@w and id=='j3_mS-'").set_index(['frame','metric'])
    for k in ['C96','C128','N96','N128']:
        assert d1.loc['carry','dq'][k]>0 and d1.loc['fixed','dq'][k]>0
        for met in ['drho','dG']:
            assert d1.loc['carry',met][k]>0 and d1.loc['fixed',met][k]<0
for _,a in read('posthoc_weights').query("window=='late' and id=='j3_mS-'").groupby(['team','n']):
    tab=a.pivot(index='mode',columns='arm',values='rho')
    assert ((tab.r32-tab.r00)>0).to_dict()==dict(fixed=False,primary=True,tangent=True,weight=False)
p=read('B_probe').query('frozen')
assert (len(p),(p.rhs_abs>=1e-14).sum(),(p.J_abs>=1e-14).sum(),(p.sym_abs>=1e-13).sum())==(18,1,5,4)
print("PASS. Both reviews, links, figures, manifest counts, signs, origin and direction tests, numerical exclusions and post-seal controls verified.")
