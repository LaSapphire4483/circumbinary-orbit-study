"""Trace changes to the B checks and verify the order of the 13-stage tableau using exact order conditions."""
from fractions import Fraction as Q
from pathlib import Path
import subprocess,os,hashlib,csv,json,re,math,functools
from collections import Counter
NE=Path(os.environ['N']);CO=Path(os.environ['B']);T=os.environ['T0'];N=os.environ['N0']
def git(r,*args):return subprocess.check_output(['git','-C',os.environ[r],*args])
out=[]
p='round-05/stage-19/neon/'
for rev in git('R','rev-list','--reverse',T+'..'+N).decode().split():
    if rev in (N,) or rev.startswith(('d21924c','64725d0')):continue
    seal=git('R','show',rev+':'+p+'seal_B_prereg.txt')
    for line in seal.decode().splitlines():
        sha,f=line.split()
        assert f.startswith(p)
        assert hashlib.sha256(git('R','show',rev+':'+f)).hexdigest()==sha
    s=git('R','show',rev+':'+p+'src/run_s19_b.py').decode()
    for f in ['preregistration_B.zh.md','preregistration_B.en.md','src/rk8_var_s19.c']:assert git('R','show',rev+':'+p+f)==(NE/f).read_bytes()
    assertions=[t.strip() for t in s.splitlines()if 'assert ' in t and any(w in t for w in ['jac_rel','by_h','max_kep','symp1'])]
    out.append(dict(rev=rev,utc=git('R','show','-s','--format=%cI',rev).decode().strip(),sha256=hashlib.sha256(seal).hexdigest(),kepler_n=96000 if '20, 96000,' in s else 4096,assertions=' / '.join(assertions)))
with open('threshold_history.csv','w')as h:
    w=csv.DictWriter(h,out[0]);w.writeheader();w.writerows(out)
print('Neon B snapshots',len(out),'all manifest checks valid, preregistration text and C source unchanged')
for row in out:print(row['rev'][:7],row['utc'],row['kepler_n'],row['assertions'])
for pre,names in [('19a5513',['registration.md','registration.sha256']),('6e91181',['tangent.cpp','engine.py','build.sh']),('69eb370',['raw.sha256',*[str(f.relative_to(CO))for f in (CO/'raw').glob('*.npz')]])]:
    for name in names:assert git('W','show',pre+':round-05/stage-19/codex/'+name)==(CO/name).read_bytes()
    print('Codex',pre,len(names),'unchanged')
# Exact rational elementary weights for rooted trees. No eval of external code.
s=(NE/'src/rk8_var_s19.c').read_text().split('static inline void step_rk8_var_kahan_s19')[-1].split('static const double c[13] = {')[-1]
def vals(t):
    def digit(a):
        y=[Q(k.strip())for k in a.strip().split('/')]
        return y[0] if len(y)==1 else y[0]/y[1]
    return [digit(a)for a in t.split(',')if a.strip()]
c=vals(s.split('};')[0]);b=vals(s.split('static const double b8[13] = {')[1].split('};')[0])
mat=[vals(a) for a in re.findall(r'\{([^{}]+)\}',s.split('static const double a[13][12] = {')[1].split('};')[0])]
assert len(mat)==len(c)==len(b)==13 and [sum(a)for a in mat]==c
# List rooted trees in non-decreasing order by size, a tree is a tuple of subtree ids.
T=[];size=[];P=[];gamma=[]
def forests(rem,lo):
    if rem==0:yield ();return
    for k in range(lo,len(T)):
        if size[k]>rem:return
        for rest in forests(rem-size[k],k):
            yield (k,)+rest
for n in range(1,10):
    count=fail=0
    for f in list(forests(n-1,0)):
        t=[math.prod(P[k][j]for k in f)for j in range(13)]
        g=n*math.prod(gamma[k]for k in f)
        if sum(bi*ti for bi,ti in zip(b,t))!=Q(1,g):fail+=1
        count+=1;T.append(f);size.append(n);gamma.append(g)
        P.append([sum(ij*t[j]for j,ij in enumerate(row))for row in mat])
    print('Order',n,'trees',count,'failed',fail);assert (fail==0)==(n<=8)
