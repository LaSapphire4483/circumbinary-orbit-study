"""Bilingual and offline report audit."""
import re,base64,html.parser
from pathlib import Path
import pandas as pd
import numpy as np
class Document(html.parser.HTMLParser):
    def __init__(self):
        super().__init__()
        self.images=[];self.ids=[];self.links=[]
    def handle_starttag(self,tag,attrs):
        a=dict(attrs)
        if tag=='a':
            assert a['href'].startswith('#')
            self.links.append(a['href'][1:])
        if tag=='details':self.ids.append(a['id'])
        if tag=='img':
            assert a['src'].startswith("data:image/png;base64,")
            self.images.append(base64.b64decode(a['src'].split(',')[1],validate=True))
digits=[]
for lang in ['zh','en']:
    md=Path(f'report.{lang}.md').read_text()
    for path in re.findall(r'\]\(([^)]+)\)',md):
        assert Path(path).is_file(),path
    tables=[r for r in md.splitlines() if r.startswith('|')]
    digits.append([re.findall(r'[+−-]?\d[\d,.]*[⁻⁰¹²³⁴⁵⁶⁷⁸⁹]*',r)for r in tables if not r.startswith('|---')])
    d=Document();d.feed(Path(f'report.{lang}.html').read_text())
    assert len(d.images)==3 and len(d.links)==len(d.ids)==len(set(d.ids)) and sorted(d.links)==sorted(d.ids)
    assert d.images==[Path(f'figures/{n}.{lang}.png').read_bytes() for n in ['sampling','comparison','gains']]
    print(lang,len(tables),'table lines',len(d.ids),'linked supplements',len(d.images),'embedded images')
assert digits[0]==digits[1],[(x,y)for x,y in zip(*digits)if x!=y]
def table(name):return pd.read_csv(name+'.csv',float_precision='round_trip')
assert table('runs').steps.sum()==716800000 and table('pair_runs').steps.sum()==71680000
assert table('scalar_check').raw_equal.sum()==32 and table('events').empty
assert len(table('edges'))==16*401 and table('verdict').status.eq('pass').all()
assert table('cadences').total.sum()==29288
g=table('cadences').query('team=="N" and n==128000 and arm=="X" and obs=="velocity" and k>=8000')
assert list(g.detected)==[5,5,4] and list(g.total)==[16,8,4]
assert max(table('samples').wind)<2.14e-12
z=table('envelopes').query('t==1520').set_index('direction')
assert z.loc['momentum','within_scale'] and z.loc['momentum','max_ratio']<.402
assert not z.loc['position','within_scale']
print('Bilingual table digits and numerical claims verified.')
