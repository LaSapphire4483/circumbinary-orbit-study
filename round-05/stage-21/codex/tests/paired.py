"""Post-run tabulation. The frozen score and its conditions remain unchanged."""
import numpy as np
from summarize import rd,put,resolved
z=rd('observations')
z=z[z.window.isin(['1740','late','full','1730'])]
ev=rd('tests/domains')
pairs=[]
for j in ev.itertuples():
    for kind in ('carry','fixed'):
        a=z[(z.id==j.id)&(z.arm==j.arm)&(z.window==j.window)&(z.kind==kind)].sort_values('n')
        result=dict(id=j.id,arm=j.arm,window=j.window,kind=kind,primary=j.status,usable=False)
        if a.empty:
            assert j.status=='censored'
            result.update(reason='censored')
        else:
            p,q=list(a.itertuples())
            if kind=='carry':assert abs(p.grid-j.rel_D)<1e-12*max(1,p.grid)
            stable=p.near==q.near and p.phase_ok==q.phase_ok
            flags=resolved(p.rho-.02,q.rho-.02)
            ok=p.valid and q.valid and stable and flags and j.status=='D_grid_pass'
            result.update(usable=ok,reason='ok'if ok else ('D'if j.status!='D_grid_pass'else 'precision'if not(p.valid and q.valid)else 'class'if not stable else 'threshold'),
                          rho96=p.rho,rho128=q.rho,q96=p.q,q128=q.q,G96=p.G,G128=q.G,near=q.near,phase_ok=q.phase_ok,grid=p.grid,abs_grid=p.gridabs,
                          col=max(p.col,q.col),reconstruction=max(p.sumerr,q.sumerr),threshold=flags)
        pairs.append(result)
g=put('tests/paired',pairs)
print(g.groupby(['kind','window','reason']).size().to_string())
usable=g.query('usable==True')
pri=usable[usable.kind=='carry']
assert len(pri)==65*4
sub=rd('supplement/weights').merge(pri[['id','window','arm']],on=['id','window','arm'])
assert len(sub)==2*len(pri)
for field in ('achievable','in_band'):assert sub.groupby(['id','arm','window'])[field].nunique().max()==1
print(sub[sub.n==128000].groupby(['window','in_band','achievable']).size().to_string())
# All sign flips, paired subtraction and threshold changes versus the reference.
allx=[]
for (name,window,kind),d in g.groupby(['id','window','kind']):
    if name.endswith('_ref'):continue
    base=name[:2]+'_ref'
    def fetch(key):
        b=g[(g.id==key)&(g.window==window)&(g.kind==kind)].set_index('arm').loc[['r00','r16','r32']]
        if not b.usable.all():return {}
        fields={}
        for key in ('rho','G','q'):
            v=b[[key+'96',key+'128']].values
            for arm,vals in zip(('0','half','1'),v):fields[key+arm]=vals
            fields['delta_'+key]=v[-1]-v[0]
            fields['C_'+key]=v[1]-.5*(v[0]+v[2])
        return fields
    a,h=fetch(name),fetch(base)
    for metric,y in h.items():
        item=dict(id=name,reference=base,window=window,kind=kind,metric=metric,available=bool(a))
        if a:
            x=a[metric];dx=x-y
            threshold=metric in ['rho0','rhohalf','rho1']
            item.update(value96=x[0],value128=x[1],ref96=y[0],ref128=y[1],diff96=dx[0],diff128=dx[1],resolved=resolved(*dx),
                    sign_change=(x[1]*y[1]<0 and resolved(*x) and resolved(*y)),near_change=((x[1]<=.02)!=(y[1]<=.02)) if threshold else None)
        allx.append(item)
f=put('tests/versus_zero',allx)
for k in ['1740','late']:
    d=f.query("available and kind=='carry' and window==@k and resolved")
    print(k)
    for m in ['delta_q','C_q','rho0','rhohalf','rho1','G1']:
        t=d[d.metric==m]; r=t.loc[t.diff128.abs().idxmax()]
        print(m,r.id,r.diff128)
t=rd('tests/second')
z['run']=z.id+'_'+z.n.astype(str)+'_'+z.arm
r=t.merge(z,on=['run','window','kind'],validate='1:1').merge(usable[['id','arm','window','kind']],on=['id','arm','window','kind'])
print('Rescore for eligible runs',len(r),'max q, rho, abs G, relative G',r.err_q.max(),r.err_rho.max(),r.err_G.max(),(r.err_G/r.G).max())
