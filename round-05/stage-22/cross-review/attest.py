"""Version, observational convention and publication-scope checks after the paired rescore."""
from compare import *
import hashlib,csv,re,subprocess as sp
Z,P,R,E,U,V=[Path(os.environ[x])for x in 'Z P R E U V'.split()]
def git(path,*args):return sp.check_output(['git','-C',str(path),'--no-lazy-fetch',*args])
def sha(b):return hashlib.sha256(b).hexdigest()
def attest():
    sha1=(C/'records/kernel.commit').read_text().strip()
    assert sha((C/'forecast.csv').read_bytes())=='78dd3762cffd761aa3e8438add64e750bffd8aaa8493bf8d44d69469789e02e3'
    for k in ('TASK-05-22.en.md','TASK-05-22.md'):assert (P/k).read_bytes()==(C/'records'/k).read_bytes()
    assert (C/'records/shared.sha256').read_bytes()==(E/'MANIFEST.sha256').read_bytes()
    assert (N/'src/analyze_s22_b_v2.py').read_text().replace('import time\n','',1)==(N/'src/analyze_s22_b.py').read_text()
    digits=rd(N/'corrections/corrections_numeric_audit.csv')
    for u in [digits,rd(N/'corrections/corrections_prose_audit.csv'),src('report_numeric_audit')]:
        assert u.ok.all() and u.last_digits.max()<=(.50001 if u is digits else .500001)
    for f in (N/'data/b2_frozen_forecast.sha256').read_text().splitlines():
        h,path=f.split();assert sha((N/'data'/Path(path).name).read_bytes())==h
    a=src('b_obs_all');x=common('N','observations')
    w=x.merge(a,left_on=['id','window','mode','n','remove'],right_on=['id','window','direction','n',a.arm.map({'r00':0,'r32':1})],suffixes=['','_published'],validate='1:1')
    assert len(w)==6624
    assert w.valid.all() and w.pair_qualified.all() and w.near_2pct.eq(w.rho<=.02).all()
    assert np.allclose(w.grid,w.pair_grid_D_rel,rtol=1e-10,atol=1e-15)
    assert np.allclose(w.grid.where(w.n==96000,0),w.grid_D_rel,rtol=1e-10,atol=1e-15)
    assert np.allclose(w.rho,w.rho_M,rtol=0,atol=3e-14)
    assert np.allclose(w.rD,w.rho_D,rtol=0,atol=1e-14)
    r=src('b1_weight_roots');u=r[r.window.isin(pw)];a=[]
    for sheet,rows in [('primary',u),('all_four',r)]:
        for q in [96,128]:
            for k in [1,2]:
                p=rows.pivot(index=['id','window','equation'],columns='tangent',values=f's_root{k}_{q}')
                s=(p.t-p.u).abs()
                a.append(dict(scope=sheet,n=q*1000,root=k,max_shift=s.max(),point=' '.join(s.idxmax()),max_analytic_brentq=rows.max_analytic_vs_brentq.max(),max_analytic_where=' '.join(rows.loc[rows.max_analytic_vs_brentq.idxmax(),['id','window','equation','tangent']].tolist())))
    put(pd.DataFrame(a),'B_release_scope')
    print('Stage 22 checks complete. Frozen forecast',sha1,sha((C/'forecast.csv').read_bytes()))
    print('Stage 21 numeric checks supplied',len(digits),'Stage 22 numeric checks supplied',len(src('report_numeric_audit')))
    z=rd('posthoc_order.csv')
    assert len(z[z.window.isin(pw)&(z.nroots==2)])==64
    for t,z in rd('B_four.csv').groupby('team'):
        f=z[z.window.isin(pw)];assert (f.sq*f.sr*f.sg!=0).all()
    print('Primary and extra windows are indexed separately.')
if __name__=='__main__':attest()
