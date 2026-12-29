"""Package checks. Validate bilingual tables, local assets and production totals."""
import pandas as pd, numpy as np, re
from pathlib import Path
from html.parser import HTMLParser
from collections import Counter
class Reader(HTMLParser):
    def __init__(self):
        super().__init__();self.anchors=[];self.dest=[];self.images=0
    def handle_starttag(self,tag,items):
        kv=dict(items)
        if tag=='a':
            assert kv['href'].startswith('#');self.anchors.append(kv['href'][1:])
        if tag=='details':self.dest.append(kv['id'])
        if tag=='img':
            assert kv['src'].startswith('data:image/png;base64,')
            self.images+=1
tables=[]
for code in ('zh','en'):
    t=Path('report.'+code+'.md').read_text()
    h=Path('report.'+code+'.html').read_text()
    q=Reader();q.feed(h)
    links=re.findall(r'(?<!!)\[[^\]]+\]\((?!report\.)([^)]+)\)',t)
    assert len(links)==len(q.anchors) and sorted(q.anchors)==sorted(q.dest) and q.images==2
    for url in links:
        assert Path(url).is_file() and Path(url).name in h
    print(code,'links',len(links),'images',q.images)
    tables.append([re.findall(r'[0-9]+(?:[.][0-9]+)?',k)for k in t.splitlines() if k.startswith('|')])
assert tables[0]==tables[1]
r=pd.read_csv('runs.csv')
assert r.steps.sum()==180992000 and r.samples.sum()==921600 and not r.guard.any() and not r.timeout.any()
c=pd.read_csv('cadences.csv')
q=c[(c.observer=='canonical')&(c.filter_P0==0)&(c.arm.isin(['full','drop10']))]
for (arm,n),row in q.groupby(['arm','n']):
    counts=' / '.join(map(str,row.sort_values('rate')['returns']))
    for lang in ('zh','en'):assert counts in Path('report.'+lang+'.md').read_text()
assert len(pd.read_csv('check-angles.csv'))==16
print('Reports agree on table numbers, sample counts, links and images.')
