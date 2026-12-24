"""Check archive integrity and the reported findings, without running new orbits."""
import numpy as np, csv, hashlib
from pathlib import Path
def get(name):
    with open('data/'+name+'.csv') as f:return list(csv.DictReader(f))
def check(name,test):
    if not test:raise AssertionError(name)
    print('PASS',name)
for row in Path('freeze.txt').read_text().splitlines()[1:]:
    h,n=row.split()
    check(n,hashlib.sha256(Path(n).read_bytes()).hexdigest()==h)
pairs=get('archived_pairs')
for tag,count in [('B3',[0,14,0]),('I2',[16,14,0]),('I1',[16,13,16])]:
    group=[r for r in pairs if r['tag']==tag]
    check(tag+' archived pairs',sorted(int(r['i']) for r in group)==list(range(16)) and
          [sum(r[m]=='sustained_capture' for r in group) for m in ['Nbody','quad','emp']]==count)
check('14 temporary captures',sum(r['tag']=='I2' and r['emp']=='temporary_capture' for r in pairs)==14)
for f in Path('data/runs').glob('*.npz'):
    dat=np.load(f)
    t=dat['t'];y=dat['states']
    q=np.loadtxt('data/'+f.stem.rsplit('_',1)[0]+'.txt')
    check(f.stem, np.all(np.diff(t)>0) and np.isfinite(y).all() and np.max(abs((q-q[0])-(y[0]-y[0,0])))<1e-12)
dec=get('decisions')
check('migration count and late lock',len(dec)==10 and all((r['lock']=='True')==('B3' not in r['key']) for r in dec))
check('smooth reversals',min(int(r['smoothed_rev']) for r in dec if r['lock']=='True')>0)
for h in ('500','250'):
    z=[r for r in dec if r['key'].startswith('I2') and r['key'].endswith(h)]
    check('H2 '+h,len(z)==3 and sum(r['H2']=='True' for r in z)==2)
s=get('shadows')
check('copies',len(s)==81 and max(float(r['err_W']) for r in s)<.25)
z=[r for r in s if r['key'].startswith('I2') and r['ias']=='False' and float(r['frac'])>=.9]
check('correlated late samples',len(z)==40 and min(float(r['margin_W']) for r in z)>8.41 and sum(float(r['e_free'])<=.2 for r in z)==8 and sum(abs(float(r['offset_W']))<=3 for r in z)==33)
ias=[r for r in s if r['ias']=='True']
check('copy IAS15 spot checks',len(ias)==3 and all(abs(float(r['offset_W'])-float(next(x for x in z if x['key']==r['key'] and float(x['frac'])==1)['offset_W']))<.0055 for r in ias))
replay=get('ode_replay')
check('no clip',len(replay)==32 and max(float(r['emax']) for r in replay)<.2)
bb=next(r for r in get('bounds') if r['tag']=='I2')
check('angle bound',24.89<float(bb['turns_final20'])<24.91 and min(float(r['late_range_turns']) for r in replay)>24.91)
br=get('branch')
check('matched fixed states',len(br)==20 and all(r['ok']=='True' for r in br))
check('Jacobi range',max(float(r['J_rel']) for r in br)<8e-7)
def B(key):return next(x for x in br if x['key']==key)
for e in ['150','175','200']:
    wh,ia=[B('ref_0_'+e+'_'+k) for k in ['wh','ias']]
    check('paired reconstruction '+e,abs(float(wh['residual_W']))<.153 and abs(float(ia['residual_W'])-float(wh['residual_W']))<.01 and all(max(float(r['span_deg']),float(r['span_alt_deg']))<110 and int(r['rev'])>0 for r in [wh,ia]))
check('configuration change',float(B('near_0_175_wh')['span_deg'])>80*360 and float(B('ref_90_175_wh')['span_deg'])>35*360)
check('counterexample retained',float(B('near_0_200_wh')['span_deg'])<280 and float(B('near_0_200_wh')['residual_W'])>28)
