"""Offline checks for the review bundle. No repository, credentials or network required."""
from pathlib import Path
from collections import Counter
import csv,hashlib,math,re
root=Path(__file__).resolve().parent
def rows(k):
    with (root/(k+'.csv')).open() as f:return list(csv.DictReader(f))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def check():
    for lang in ['zh','en']:
        p=root/('review.'+lang+'.md');s=p.read_text()
        for path in re.findall(r'\]\(([^)]+)\)',s):assert (root/path).is_file(),path
        for item in ['0.00038811','0.00143062','0.002802','0.1137','−0.4512','+0.3110','1.022807','1.024799','24','161,280,000','17,920,000','1726.698168','1727.270749','1726.654566','0.01744','0.01782']:assert item in s,item
        assert not any(ord(c)<32 and c not in '\t\n\r' for c in s)
    inv=rows('inventory');assert len(inv)==281 and len(set(r['path']for r in inv))==281
    assert Counter(r['team']for r in inv)=={'N':149,'C':132}
    assert all(not r['changed'] and not r['missing']for r in rows('seals'))
    a=rows('A_crossings');core=['late','1740']
    for t in 'CN':
        for w,k in zip(core,[5,4]):
            g=[r for r in a if r['team']==t and r['window']==w and r['usable']=='True']
            assert len(g)==33 and sum(r['change']=='True' for r in g)==k
    assert len(rows('A_missing_windows'))==34
    assert len(rows('A_links'))==274 and all(r['ok']=='True' for r in rows('A_links'))
    assert sum(r['passed']=='False' for r in rows('A_corrections'))==4
    pairs=rows('B_raw_pairs');assert len(pairs)==72 and sum(int(r['steps_each'])for r in pairs)==161280000
    assert sum(int(r['samples'])for r in pairs)==368712 and all(r['valid_to']=='1740'for r in pairs)
    assert sum(r['C_identical']=='1.0'for r in pairs)==24 and sum(r['N_identical']=='1.0'for r in pairs)==16
    rep=rows('matched_replays');assert Counter(r['stage']for r in rep)=={'21':6,'22':12}and all(r['identical']=='1'for r in rep)
    g=rows('B_agreement')
    for r in g:
        if r['key'] in 'sq sr sg side w1sign w2sign t1sign t2sign Isign nroots nroots96 sbase sfixed'.split():assert int(r['different'])==0
    for team in 'CN':
        def prim(k):return [r for r in rows(k)if r['team']==team and r['window'] in core]
        r=prim('B_roots');assert Counter(a['nroots']for a in r)=={'0':4,'1':108,'2':176}
        assert all(a['resolved']=='True' and float(a['max_drift'])<1.60e-7 for a in r)
        u=prim('B_direct_substitution');assert len(u)==920 and max(float(a['residual'])for a in u)<2.48e-10
        signs=prim('posthoc_order')
        assert Counter(a['inside']for a in signs if a['nroots']=='2')=={'-1.0':16,'1.0':16}
        m=prim('B_four');assert len(m)==144 and all(r['sq']!='0'and r['sr']!='0'and r['sg']!='0'for r in m)
        for w in core:
            x={(r['id'],r['mode'],i):float(r['rho'+i])<=.02 for r in m if r['window']==w for i in '01'}
            assert sum(v!=x[id,'F',i] for (id,k,i),v in x.items() if k=='T')==10
        a=prim('B_forecast_scores')
        for h,y,z in [('C128',15,15),('N96',24,20)]:
            g=[r for r in a if r['history']==h]
            assert len(g)==4 and sum(int(r['hits'])for r in g)==y and sum(int(r['base'])for r in g)==z
            assert all(r['points']=='6'and r['unresolved']=='0' for r in g)
    assert all(abs(float(r['diff']))<1e-9 for r in rows('B_frozen_check'))
    r=rows('posthoc_direct');assert len(r)==32 and sum(int(t['steps'])for t in r)==4*17920000
    for r in rows('posthoc_signs'):
        sign=(1 if r['id']=='j1_p1' else -1)*(1 if r['slot']=='inside' else -1)
        assert int(r['Dsign'])==int(r['Mvsign'])==sign and float(r['maxcol'])<3.69e-6 and float(r['maxgrid'])<1.90e-8
    manifest=root/'MANIFEST.sha256'
    if manifest.exists():
        for line in manifest.read_text().splitlines():
            h,k=line.split('  ',1);assert sha(root/k)==h,k
    print('PASS | inventory, headers, gates, two observers, roots, holdouts, post-seal runs, report links, manifest if present')
if __name__=='__main__':check()
