"""Portable assertions for the packaged review, independent of original array storage."""
from pathlib import Path
import csv,hashlib,json,base64,re
from collections import Counter
from html.parser import HTMLParser
assert __debug__, 'Run without -O'
def data(tag,count=None):
    with open(tag+'.csv')as f:a=list(csv.DictReader(f))
    if count is not None:assert len(a)==count,(tag,len(a))
    return a
def m(x):return float(x)
def nochange(x):return all(m(r['changed'])==0 and m(r['guards'])==0 for r in x)
def digest(a):return hashlib.sha256(a).hexdigest()
if Path('MANIFEST.sha256').exists():
    for ln in Path('MANIFEST.sha256').read_text().splitlines():
        h,name=ln.split('  ',1);p=Path(name)
        assert len(p.parts)==1 and p.is_file()and not p.is_symlink()and digest(p.read_bytes())==h,name
assert Counter(r['team']for r in data('inventory',191))=={'C':87,'N':104}
seals=data('seal_history',4)
assert all(not s['different_final']and not s['invalid']for s in seals)
assert seals[-1]['rev']=='20bda5be606ae3d6e49eae189e39f145d35651c4'
assert seals[-1]['sha']=='4d12eea17350b6903f92d53c530df9a03ccb9ab06a759052c88ed81281953167'
assert [int(x['count'])for x in seals]==[4,36,4,103]
archive=data('A_original',32)
assert sum(int(x['local_count'])for x in archive)==5320
assert all(x['crossings']=='1'and m(x['abs_dG'])==0 for x in archive)
assert nochange(data('old_replay',4))
assert all(int(x['steps'])==20*int(x['n']) and x['guard']=='0'for x in data('A_steps',20))
assert all(x['match_script']=='False'and x['match_seal']=='True'for x in data('A_history',7))
assert sum(x['old_checked']=='FAIL'for x in data('A_thresholds',12))==8
assert sum(int(x['trees'])for x in data('A_order',9)if x['failures']=='0')==200
assert all(not x['broken']and x['wrong_before']==x['body_mismatch']=='[]'for x in data('A_text',8))
assert [sum(int(x[k])for x in data('A_events',16)) for k in ['intervals','exits','returns']]==[446,434,430]
assert all(abs(m(x['err']))<1e-12 for x in data('A_ratios',8))
assert max(m(x['err_pct'])for x in data('A_finite',32))<1e-10
for r in data('B1_timing',16):
    assert r['censored']=='False'
    if r['source']=='N':
        assert 35<m(r['lo'])<m(r['hi'])<47 and m(r['peak_factor'])>3.19 and r['strict']=='True'
        if r['rate']=='128000':assert abs(m(r['lo'])-41.390382)<1e-6 and abs(m(r['hi'])-41.434603)<1e-6 and m(r['deltaL'])>0 and m(r['deltaQ']) < -m(r['deltaL'])
    else:assert r['separated']=='False'and abs(m(r['lo']))<.18
pairs=data('B1_matches',8)
assert sum(abs(m(r['br_shift']))for r in pairs)==1
assert all(m(r[k])==0 for r in pairs for k in ('min_shift','near_shift','peak_shift','second_shift','far_shift'))
geo=data('B2_geometry',1104)
assert all(r['qual']=='True' and m(r['griderr'])<.10 and m(r['colerr'])<.01 for r in geo)
piv={(x['center'],x['model'],x['window'],x['team'],x['n']):(x['near'],x['phase']) for x in geo}
assert all(piv[(j,k,w,t,'96000')]==piv[(j,k,w,t,'128000')]for j,k,w,t,n in piv)
assert all(r['near_same']==r['phase_same']=='True'for r in data('B2_matches',552))
assert all(m(r['col_rel'])<=.01 and r['valid_end']=='1740'for r in data('B2_checks',48))
assert all(r['good']=='True'and max(m(r[k])for k in ('A_vr','B_vr','err'))<1.e-4 for r in data('B2_split',736))
for team in ('C','N'):
    v=[x for x in data('B2_verdict',184) if x['team']==team]
    assert Counter(x['decision']for x in v)=={'mixed':88,'small':4}
    f=[x for x in v if x['window'] in ('1740','late','1730','full')]
    assert len(f)==16 and sum(x['switchE']==x['switchP']=='True'for x in f)==10
assert all((m(r['rho'])>.02)==(m(r['min_rho'])>.02)==(r['seed']=='N96' and r['model']!='L0')for r in data('posthoc_bound',96))
assert all(m(r['relJ'])<1.e-11 and m(r['bestFD'])<1.e-6 for r in data('posthoc_field',112))
assert all(m(x['scaled'])<1e-8 and int(x['missing'])==0 for x in data('table_audit'))
assert Counter(x['lang']for x in data('report_audit',472)if x['rounded']=='False')=={'en':5,'zh':5}
class AuditHTML(HTMLParser):
    def __init__(self):
        super().__init__();self.n=0
    def handle_starttag(self,tag,attrs):
        attr=dict(attrs)
        for name in ('src','href'):
            if name not in attr:continue
            v=attr[name];assert v.startswith('data:')and ';base64,'in v
            b=base64.b64decode(v.split(',',1)[1],validate=True)
            if tag=='a':assert b==Path(attr['download']).read_bytes()
            elif tag=='img':assert b.startswith(b'\x89PNG')and any(b==f.read_bytes()for f in Path().glob('*.png'))
            else:raise ValueError(tag)
            self.n+=1
assert len(json.loads(Path('panel.json').read_text()))==192
for lang in ['zh','en']:
    a=AuditHTML();a.feed(Path('review.'+lang+'.html').read_text());a.close()
    assert a.n==32
    for target in re.findall(r'\]\(([^)]+)\)',Path('review.'+lang+'.md').read_text()):assert Path(target).exists()
print('Seals, prior evidence, corrections, temporal and response comparisons, offline resources passed')
r=data('replay_summary',32)
assert all(x['bit_differences']==x['guards']=='0' for x in r)
assert sum(int(x['arrays'])for x in r)==172
assert sum(int(x['steps']) for x in r if x['tag']!='twopath')==53760000
assert sum(int(x['steps']) for x in r if x['tag']=='twopath')==17920000
print('Full post-seal native comparisons passed')
