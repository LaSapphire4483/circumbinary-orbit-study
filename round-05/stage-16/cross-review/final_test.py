"""Final report, plotted series, table and provenance checks."""
from pathlib import Path
import hashlib,re,base64,html.parser
import pandas as pd,numpy as np
class Audit(html.parser.HTMLParser):
    def __init__(self):
        super().__init__()
        self.links=[];self.fig=[];self.ids=[]
    def handle_starttag(self,k,a):
        a=dict(a)
        if k=='img':self.fig.append(base64.b64decode(a['src'].split(',')[1],validate=True))
        if k=='a':
            assert a['href'].startswith('#')
            self.links.append(a['href'][1:])
        if k=='details':self.ids.append(a['id'])
p=[]
for lang in ['zh','en']:
    d=Audit();d.feed(Path(f'review.{lang}.html').read_text())
    assert sorted(d.links)==sorted(d.ids) and len(set(d.ids))==len(d.ids)
    assert d.fig==[Path(f'figures/{n}.{lang}.png').read_bytes() for n in ['sampling','programs']]
    text=Path(f'review.{lang}.md').read_text()
    assert all(Path(k).is_file()for k in re.findall(r'\]\(([^)]+)\)',text))
    rows=[re.findall(r'[0-9]+(?:[.,][0-9]+)?',r)for r in text.splitlines() if r.startswith('|')]
    p.append(rows)
    print(lang,len(d.links),'embedded tables and notes,',len(d.fig),'images',len(rows),'table lines')
assert p[0]==p[1]
def rd(n):return pd.read_csv(n+'.csv',float_precision='round_trip')
m=rd('matched')
for i,s in enumerate(['C96','C128','N96','N128']):
    data=[m.query('arm==@a and seed==@s and future==@n').iloc[0]['can'] for a in 'YD' for n in (96000,128000)]
    vals=[round(x,4 if j<2 else 8)for j,x in enumerate(data)]
    assert vals==list(map(float,p[0][7+i][1:])),(vals,p[0][7+i])
grid=rd('by_grid').query('arm=="Y"')
assert len(m)==16 and len(grid)==4 and sum(grid.C_over_10>0)==3 and sum(grid.N_over_10>0)==2
assert (m.query('arm=="Y"').first_10>0).sum()==6
assert m.query('arm=="D"').can.max()<.000232
assert abs(m['can'].max()-36.686485)<1e-6
assert not rd('A-residuals').bad.any()and not rd('B-residuals').bad.any()
assert rd('transitions').empty and rd('clocks')['T'].eq(-1).all()
assert rd('restarts').edge_bits.sum()==104 and rd('restarts').sample_bits.sum()==104
assert rd('controls').guards.sum()==8
assert len(rd('A-offsets'))==92 and len(rd('gradients'))==384
assert rd('A-local').query('margin>0').shape[0]==5
assert len(rd('observations'))==192
assert rd('observations').wind.max()<1e-9
print('Bilingual figures, links, displayed values, outcomes and cross-checks passed')
