"""Reconstruct every numeric Markdown table entry independently from the two-grid results."""
from pathlib import Path
import csv,re
def rows(k):
    return list(csv.DictReader(Path(k+'.csv').open()))
def src(k,**kw):
    return [r for r in rows(k) if r.get('n','128000')=='128000' and r['kind']=='carry' and all(r[s]==v for s,v in kw.items())]
def one(k,**kw):
    a=src(k,**kw)
    assert len(a)==1,(k,kw,len(a))
    assert a[0].get('valid','True')=='True'
    return a[0]
def numbers(r,keys,fmt):return [format(float(r[k]),fmt) for k in keys]
def test(lang):
    content=Path('report.'+lang+'.md').read_text()
    matches=re.findall(r'(?m)(?:^\|.*\|\n)+',content)
    assert len(matches)==4
    data=[[[f.replace('−','-')for f in row.split('|')[1:-1]]for row in block.strip().splitlines()[2:]]for block in matches]
    names=['C128 · C','C128 · N','N96 · C','N96 · N']
    late='后五段' if lang=='zh' else 'Late'
    def win(w):return 'late' if w==late else w
    for label,*nums in data[0]:
        v=src('observations',id='j%d_ref'%names.index(label),window='late')
        assert nums==[format(100*float(r['rho']),'.3f')for r in sorted(v,key=lambda x:x['arm'])if r['arm'].startswith('r')]
    for label,w,*nums in data[1]:
        v=one('curvature',id='j%d_ref'%names.index(label),window=win(w))
        assert nums[:-1]==numbers(v,['dq','Cq','length','logterm'],'.6f')
        assert float(v['peak_lambda'])==1/int(nums[-1].split('/')[1])
    for hist,w,*nums in data[2]:
        v=one('timing',history=hist,window=win(w),field='q')
        assert nums[:-1]==numbers(v,['early','late','full','interaction'],'+.5f')
        assert nums[-1]==format(float(v['relative']),'.1%')
    for hist,shift,*nums in data[3]:
        key='j'+('1'if hist=='C128'else '3')+'_mL'+shift[0]
        for w,num in zip(['1740','late'],nums):
            v=src('comparisons',comparison='same_phi10',metric='dq',window=w,id=key)
            if v:assert v[0]['resolved']=='True' and num==format(float(v[0]['x128']),'+.5f')
            else:assert key=='j1_mL-' and num in ['缺配对','Unavailable']
    assert list(map(len,data))==[2,8,4,4]
    print(lang,'all 18 numeric rows matched')
for lang in ['zh','en']:test(lang)
