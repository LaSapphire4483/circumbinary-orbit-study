"""Consistency and standalone-document checks with no network reads."""
from base64 import b64decode
from pathlib import Path
from html.parser import HTMLParser
import hashlib
import pandas as pd
def read(name):return pd.read_csv(name+'.csv',keep_default_na=False,float_precision='round_trip')
class Parse(HTMLParser):
    def __init__(self):
        super().__init__()
        self.img=self.link=self.tables=0
    def handle_starttag(self, tag, args):
        a=dict(args)
        assert tag not in ('script','link','iframe','object')
        if tag=='table': self.tables+=1
        if tag in ('img','a'):
            url=a['src' if tag=='img' else 'href']
            assert url.startswith('data:') and ';base64,'in url
            obj=b64decode(url.split(',')[1],validate=True)
            if tag=='a':
                assert obj==Path(a['download']).read_bytes()
                self.link+=1
            else:
                assert obj==Path('figures/'+['relay','axes'][self.img]+'.'+lang+'.png').read_bytes()
                self.img+=1
for lang in ['en','zh']:
    parser=Parse()
    parser.feed(Path(f'review.{lang}.html').read_text())
    assert (parser.img,parser.link,parser.tables)==(2,25,3),(lang,parser.img,parser.link,parser.tables)
    print(lang,'verified all images, downloads and tables')
assert len(read('raw_inventory'))==288 and not read('raw_checks').violations.sum()
assert (read('raw_checks').groupby('team')['count'].sum()==1228944).all()
for name in ('clocks','dense'):
    df=read(name)
    assert len(df)==128 and df.censored.all() and (df['first']==-1).all() and not df[['direction','returns','reexits']].to_numpy().any()
assert read('events').empty
assert read('A_replays').bitwise.all() and len(read('A_replays'))==72
assert read('replay').dense.all() and len(read('replay'))==80
a=read('A_windows').query('stat=="rms" and cadence=="256_per_seg_right" and region=="1720-1740"')
assert a.ratio_d.round(3).tolist()==[16.071,15.846]
p=read('contrasts').query('window=="full"')
assert p.query('effect=="solver"').can.max().round(6)==0.018737
for seed,interval in [('C128',(36.68,36.69)),('N96',(.069,.071))]:
    d=p.query('effect=="source" and seed==@seed')
    assert len(d)==8 and d.can.between(*interval).all()
assert (read('quality').query('1721<=t<=1726').strict).all()
w=read('response').query('t==1740')
assert len(w)==32
assert w.query('seed=="N96" and eps==1e-7').res.between(.772,.983).all()
assert w.query('seed=="C128" or eps==1e-8').res.max()<.114
assert read('ratios_edges').query('t==1740').S_ratio.between(.41878,.41889).all()
assert read('single_side').query('t==1740').pass_all.all()
assert read('kepler').filter(regex='rel_').max().max()<4.1e-6
assert read('persist3_alignment').error.abs().max().round(5)==54.78894
print('All review assertions passed')
