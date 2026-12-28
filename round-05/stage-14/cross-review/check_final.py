import base64,re,hashlib
from html.parser import HTMLParser
from pathlib import Path
import pandas as pd,numpy as np
class Parser(HTMLParser):
    def __init__(self):
        super().__init__();self.dest=set();self.links=[];self.images=[]
    def handle_starttag(self,tag,params):
        q=dict(params)
        if 'id' in q:self.dest.add(q['id'])
        if tag=='a':self.links.append(q['href'])
        if tag=='img':self.images.append(q['src'])
for lang in ['zh','en']:
    r=Parser();r.feed(Path(f'review.{lang}.html').read_text())
    assert len(r.links)==10 and all(x.startswith('#') and x[1:] in r.dest for x in r.links)
    assert len(r.images)==1 and base64.b64decode(r.images[0].split(',',1)[-1])==Path(f'figures/comparison.{lang}.png').read_bytes()
    print('offline',lang, len(r.links),'tables and links OK')
for file,n in [('events',16),('clocks',64),('sampling',64),('audit-a',32),('a-replays',8),('effects',80),('angles',804),('harmonics',160),('native',6),('replay',16),('observers',16),('gaps',16),('phase-check',16)]:
    assert len(pd.read_csv(file+'.csv'))==n
s=pd.read_csv('sampling.csv')
for i,a in enumerate(['full','drop10','drop11','both']):
    q=s[s.arm==a];assert set(q['first'])=={[1383.21875,1422.625,-1,-1][i]}
    assert set(q[q.rate==64]['count'])=={[6,8,0,0][i]}
    assert set(q[q.rate==32]['count'])=={[2,2,0,0][i]}
    assert not q.winding.any()
c=pd.read_csv('clocks.csv')
assert not c.n_return.any()
for a,t in zip(['full','drop10','drop11','both'],[1384,1423,-1,-1]):
    assert set(c[c.arm==a]['first'])=={t}
    assert set(c[c.arm==a]['sign'])=={-1 if t>0 else 0}
e=pd.read_csv('effects.csv')
for r in e.itertuples():
    if r.effect in ('I','D-Y'):assert r.relation=='?' and np.isnan(r.segments)
    elif r.effect=='X-F':assert r.relation=='=' and r.segments==39
    else:assert r.relation=='>' and r.segments==r.cut-(1384 if r.effect=='Y-F' else 1423)
w=pd.read_csv('report-check.csv')
assert (abs(w.csv-w.from_raw)<1e-6).all() and (abs(w.report-w.csv)>0.0005).sum()==6
m=pd.read_csv('replay.csv');assert m.samples_exact.all() and m.edges_exact.all()
d=pd.read_csv('phase-check.csv');assert d.max_phase_err_deg.max()<1e-8 and d.max_amp_err.max()<1e-10
a=pd.read_csv('angles.csv')
for _,df in a.groupby(['team','n']):
    assert [df.edge[abs(df.I)>k].min() for k in [1,10,90]]==[1302,1305,1320]
    assert ((df.D-df.Y)-(df.X-df.F)-df.I).abs().max()<1e-9
print('all reviews, clocks, bounds, sampling, phase and correction checks passed')
