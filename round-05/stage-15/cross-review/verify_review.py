from base import *
from html.parser import HTMLParser
import re
class Test(HTMLParser):
    def __init__(self):
        super().__init__();self.refs=[];self.targets=[];self.images=0
    def handle_starttag(self,tag,attr):
        it=dict(attr)
        if tag=='a':
            assert it['href'].startswith('#');self.refs.append(it['href'][1:])
        if tag=='details':self.targets.append(it['id'])
        if tag=='img':
            assert it['src'].startswith('data:image/png;base64,');self.images+=1
data=[]
for lang in ('zh','en'):
    md=Path('review.'+lang+'.md').read_text();html=Path('review.'+lang+'.html').read_text()
    t=Test();t.feed(html)
    assert len(t.refs)==9 and sorted(t.refs)==sorted(t.targets) and t.images==2
    data.append([re.findall(r'[>]?\d+(?:\.\d+)?',row) for row in md.splitlines() if row.startswith('|')])
    print(lang,len(t.refs),'details',t.images,'images')
assert data[0]==data[1]
assert len(read('A-corrections.csv'))==12 and len(read('replay.csv'))==48
assert read('replay.csv').edge_bits.all() and read('replay.csv').sample_bits.all()
assert read('residuals.csv').exceedances.sum()==0
assert len(read('gradients.csv'))==240 and len(read('B-events.csv'))==13076
assert len(read('B-clocks.csv'))==64 and len(read('B-contrasts.csv'))==160
assert len(read('B-visits.csv').query('rate==32000 and width==0'))==1582
assert read('B-support.csv').groupby('team').steps.sum().eq(180992000).all()
assert all(read('B-clocks.csv').query("arm in ['Y','D']")['T']==-1)
assert len(read('post-visits.csv').query('back>1423.09'))==1
assert np.isclose(read('B-separation.csv').query('arm=="Y" and rate==256 and obs=="canonical" and basis=="program"').peak.max(),91.86313967309118)
print('Bilingual table digits and audit checks passed')
