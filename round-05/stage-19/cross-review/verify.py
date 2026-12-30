"""Package-only verifier. Needs Python 3 standard library and no network."""
import csv,base64,re,hashlib,math
from pathlib import Path
def data(name):
    with open(name+'.csv') as f:return list(csv.DictReader(f))
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
if Path('MANIFEST.sha256').exists():
    files=set()
    for line in Path('MANIFEST.sha256').read_text().splitlines():
        h,f=line.split(maxsplit=1);p=Path(f)
        assert not p.is_absolute() and '..'not in p.parts and digest(p)==h
        files.add(p)
    assert files=={p for p in Path('.').rglob('*') if p.is_file() and p.name!='MANIFEST.sha256' and '__pycache__' not in p.parts}
    print('SHA-256 manifest OK',len(files))
for name,n,steps in [('replay',36,80640000),('extra_guard',16,35840000),('self_replay',16,35840000)]:
    a=data(name)
    assert len(a)==len({r['name']for r in a})==n and sum(int(row['steps']) for row in a)==steps
    assert all(int(r['changed'])==0 and float(r['maxabs'])==0 and int(r.get('guards',0))==0 for r in a)
    print(name,len(a),'exact',steps,'steps')
g=data('B_guards')
assert len(g)==32 and all(int(r['end'])==1740 and int(r['steps'])==20*int(r['n'])and float(r['emax'])<=.44 and float(r['sep'])<=.21 and float(r['hmin'])>0 and 0<float(r['amin'])<=float(r['amax'])<5 for r in g)
p=data('A_midpoints')
assert len(p)==16 and sum(r['requires_change']=='True'for r in p)==8
assert all(float(r['zh_new'])==float(r['en_new'])==float(r['correct'])for r in p)
assert len(data('A_telemetry'))==20 and len(data('A_rescore'))==144 and len(data('A_gates'))==36
mat=data('B_matches')
assert len(mat)==384 and all(r['numerical']==r['near_consensus']==r['phase_consensus']=='True' for r in mat)
assert max(float(r['col_rel'])for r in mat if r['window']in ('1740','late'))<3.e-9
assert len(data('B_geometry'))==864 and len(data('B_episodes'))==932
assert len(data('votes'))==408 and not any(r['status']=='split' for r in data('votes'))
assert all(r['ok']=='True'for r in data('B_cadences'))
assert all(r['censored']=='False' for r in data('B_dips'))
assert all((float(r['fit'])<=.05)==(r['seed']=='C128') for r in data('B_splits') if r['model']!='K')
assert len(data('posthoc_wide'))==24 and all(float(r['wide_error'])<float(r['old_error'])for r in data('posthoc_wide'))
assert len(data('posthoc_interval'))==96
assert len(data('threshold_history'))==7
assert all(abs(float(r['from_net'])-float(r['reported']))<1e-10 for r in data('gain_definition'))
assert sum(int(r['unmatched']) for r in data('audit_tables'))==8
for lang in ('zh','en'):
    source=Path('review.'+lang+'.md').read_text();doc=Path('review.'+lang+'.html').read_text()
    links=re.findall(r'\]\(([^)]+)\)',source)
    bits=re.findall(r'(?:src|href)="data:[^;]+;base64,([^"]+)"',doc)
    assert len(links)==len(bits)==30
    for name,enc in zip(links,bits):assert Path(name).read_bytes()==base64.b64decode(enc,validate=True)
    assert doc.count('<img ')==2 and doc.count('<table')==3 and doc.count('<script>')==1 and 'http://' not in doc and 'https://' not in doc
    assert all(x in doc for x in ['0.00189244','2.12682','1729.981875','1729.2653125','0.2745%','0.000631','ff429d5','fde00b6','321d0b2'])
    print(lang,'28 datasets, 2 figures, inline explorer OK')
print('Matched data, gates, episodes and disclosures verified')
