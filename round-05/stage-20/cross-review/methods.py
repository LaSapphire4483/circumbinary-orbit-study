"""Compare both Neon RK tableaux using exact rational coefficients and order conditions."""
from common import *
from fractions import Fraction as Q
import re,json
def table(x,letters):
    def ratio(v):
        a,*b=v.strip().split('/')
        return Q(a) / (Q(b[0]) if b else 1)
    def values(x):return tuple(ratio(a)for a in x.split(',') if a.strip())
    def text(k):return x.split('static const double '+k+' = {')[-1].split('};')[0]
    a=[values(row) for row in re.findall(r'\{([^{}]+)\}',text(letters[0]+'[13][12]'))]
    b,c=[values(text(k+'[13]'))for k in letters[1:]]
    assert len(a)==len(b)==len(c)==13 and [sum(row)for row in a]==list(c)
    return a,b,c
def forests(k,start=0):
    if not k:
        yield ()
        return
    for m in range(start,len(sizes)):
        if sizes[m]>k:break
        for f in forests(k-sizes[m],m):yield (m,*f)
ma,b,c=table((N/'src/rk8_s20.c').read_text(),['RK8_A','RK8_B','RK8_C'])
assert (ma,b,c)==table((U19/'neon/src/rk8_var_s19.c').read_text().split('static inline void step_rk8_var_kahan_s19')[-1],['a','b8','c'])
sizes=[];v=[];weight=[];results=[]
for q in range(1,10):
    errors=[]
    for t in list(forests(q-1)):
        w=q*math.prod(weight[h]for h in t)
        z=[math.prod(v[h][j]for h in t) for j in range(13)]
        v.append([sum(a*x for a,x in zip(row,z))for row in ma])
        sizes.append(q);weight.append(w)
        errors.append(abs(sum(a*x for a,x in zip(b,z))-Q(1,w)))
    results.append(dict(order=q,trees=len(errors),failures=sum(x!=0 for x in errors),max_abs=float(max(errors))))
r=save('A_order',results);print(r.to_string(index=False))
f=fix('rk8_tableau_order_audit')
assert np.array_equal(r.failures,f.n_failed)and np.array_equal(r.trees,f.n_trees)
d=json.loads((U19/'neon/data/b_preflight_checks.json').read_text())
y=read(U19/'cross-review/kepler_check.csv').iloc[0]
assert y.n==4096
u=d['pilot_1seg_checks']
values=[max(x['rel_err_ad_vs_cd4']for x in d['jacobian_checks']if x['h_cd']==h)for h in (1e-4,1e-5,1e-6,1e-7)]
values+=[d['jacobian_max_local_symp'],y.state_err,y.matrix_rel,d['kepler_max_y_err'],d['kepler_max_M_rel_err'],max(row['dense_diff_bits_vs_s18']+row['edge_diff_bits_vs_s18'] for row in u),max(row['symp_defect_1721']for row in u),max(row['col_vs_Mv_rel_1721']for row in u)]
p=fix('preflight_threshold_audit');print('preflight numeric matches',np.count_nonzero(p.measured_value==values))
assert np.allclose(p.measured_value,values,rtol=1e-13,atol=0)
orig=[np.nan,1e-10,1e-10,1e-10,1e-13,1e-11,1e-11,1e-11,1e-11,0,1e-11,1e-12]
amend=[1e-11,1e-10,1e-9,1e-8,1e-13,np.nan,np.nan,1e-9,1e-8,0,1e-7,1e-8]
def grade(thr,z):
    return 'excluded' if np.isnan(thr) else ('PASS' if z<thr or (thr==0 and z==0) else 'FAIL')
p['old_checked']=[grade(a,x)for a,x in zip(orig,values)]
p['new_checked']=[grade(a,x)for a,x in zip(amend,values)]
assert (p.old_checked==p.original_verdict.where(p.original_verdict.isin(['PASS','FAIL']),'excluded')).all()
assert (p.new_checked==p.amended_verdict.where(p.amended_verdict.isin(['PASS','FAIL']),'excluded')).all()
p.to_csv('A_thresholds.csv',index=False)
old=read(U19/'cross-review/extra_guard.csv').query('stage==19')
g=fix('stage_guard_audit')
f=old.merge(g,left_on='name',right_on='run_name',validate='one_to_one')
assert len(f)==16 and (f.steps_x==f.steps_y).all()and np.max(abs(f[['changed','guards','maxabs','extra_stage_guards_all5','state_changed','max_abs_diff']].values))==0
print('guard comparisons',len(f),'steps',f.steps_x.sum())
