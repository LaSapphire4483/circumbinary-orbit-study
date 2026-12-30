"""Post hoc checks. A direction-free bound, same condition matching, and claim scopes."""
from common import *
g=read('B2_geometry.csv');s=read('B2_strength.csv');v=read('B2_verdict.csv');d=read('B2_split.csv')
a=g[g.window.isin(['1740','late'])].copy()
e=np.sin(np.radians(a.offset)/2)**2
a['min_rho']=abs(np.tanh(a.q/2))
a['angle_sq']=(1-a.min_rho**2)*e
a['exact_residual']=a.rho**2-a.min_rho**2-a.angle_sq
a['q_alone_excludes']=a.min_rho>.02
assert abs(a.exact_residual).max()<1e-14
assert (a.q_alone_excludes==~a.near).all()
a.to_csv('posthoc_bound.csv',index=False)
print('q threshold',2*np.arctanh(.02))
print('primary point and late rho and length-only bounds')
print(a.groupby(['window','seed','model'])[['rho','min_rho']].agg(['min','max']).round(7))
print('primary extrema',a.share.min(),a.offset.max(),min(a['N'].min(),a['T'].min()))
print('grid max',a.groupby('team').griderr.max())
print('N-only grid at 1740',a[(a.team=='N')&(a.window=='1740')].griderr.max())
p=v[v.window.isin(['1740','late','full','1730'])]
print('sign flip both per 16 groups',p.groupby('team')[['switchE','switchP']].sum())
print('primary min closure-based cancellation by path',p.groupby('team')[['cancel_pct0','cancel_pct1']].min())
print('late and 1740 max grid and projected vs budget',p[p.window.isin(['1740','late'])].groupby('team')[['grid0','grid1']].max())
print('split checks')
print(d.groupby('team')[['A_vr','B_vr','err']].max())
print(d[(d.n==96000)&(d.team=='N')&(d.window=='1721')][['center','r','err']])
print('q phase shares')
print(a.groupby(['seed','model'])[['share','T','N']].min())
print('max amplitude etc')
for cols in ['A','B']:
 t=a[a.window=='1740'].pivot(index=['n','team','center'],columns='model',values=cols)
 print(cols,t.assign(down=t.L05<t.L0).groupby('center').down.sum())
print('conditions, common windows',len(v),v.groupby(['team','decision']).size())
print(s[s.window.isin(['1740','late','full','1730'])].groupby(['seed','window']).progress.agg(['min','max']))
print('late band, both impl',a[a.window=='late'].groupby(['model','seed'])[['rho','G']].agg(['min','max']))
