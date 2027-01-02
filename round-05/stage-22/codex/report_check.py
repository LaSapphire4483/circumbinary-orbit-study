import re
from pathlib import Path
import pandas as pd
def read(k):return pd.read_csv(k+'.csv',float_precision='round_trip')
texts=[Path('report.'+l+'.md').read_text()for l in ['zh','en']]
for t in texts+[Path('README.md').read_text()]:
    for k in re.findall(r'\]\(([^)]+)\)',t):assert Path(k).is_file(),k
c=read('contrast').query("window=='late'")
for key in ['j3_m4','j3_m3','j3_m2','j1_p3']:
    x=c[c.id==key].set_index('mode')
    line='|'.join([f'{x.loc[i,"drho"]*100:+.3f}'for i in 'TWJF']+[f'{x.loc[i,"deltaG"]:+.3f}'for i in 'TF']).replace('-','−')
    assert all(line in t for t in texts),line
a=read('heldout')
for (j,w),v in a[a.window.isin(['1740','late'])].groupby(['center','window']):
    vals=[];errors=[]
    for m,digits in [('drho',6),('dG',5)]:
        x=v[v.metric==m]
        vals.append(f'{x.hit.sum()} ({x.basehit.sum()})')
        errors.append(f'{x.error.abs().mean():.{digits}f}')
    line='|'.join(vals+errors)
    assert all(line in t for t in texts),line
s=read('root_substitution')
assert s.error.abs().max()<3.81e-12 and s.residual.abs().max()<2.48e-10
print('Both report tables, root checks and report links verified.')
