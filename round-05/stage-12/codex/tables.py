"""Generate language-specific report tables and validate the registered contrasts."""
from pathlib import Path
import pandas as pd
import numpy as np
import json
a=pd.read_csv('events.csv',keep_default_na=False)
f=pd.read_csv('contrasts.csv')
assert len(a)==8 and len(f)==16
assert (a.stop==1500).all() and (a.steps==200*a.n).all() and not a.guard.any() and not a.timeout.any()
assert (a['T']==a.check_T).all()
a=a.set_index(['n','arm'])
def label(x,l):
    if x<0:return '未越线' if l=='zh' else 'Censored'
    return str(x)
def res(x,l):
    if x<0:return '未达到' if l=='zh' else 'None'
    return str(x)
for lang in ['zh','en']:
    zh=lang=='zh'
    title='| 每段步数 | 方案 | 首次越线 | 方向 | 居中中值 | 连续三次首点 | 实际速度 | 返回段界 | 最大偏离 |' if zh else '| Steps | Mode | First | Sign | Median | First of 3 | Velocity | Returns at | Peak offset |'
    out=[title,'|---:|---|---:|---:|---:|---:|---:|---|---:|']
    for n in [96000,128000]:
        for arm in ['control','P','K','W']:
            u=a.loc[(n,arm)]
            mode='原引力' if zh and arm=='control' else arm
            back=u.back if u.back else '—'
            sign={0:'—',-1:'−',1:'+'}[u.sign]
            out.append(f"| {n//1000}k | {mode} | {label(u['T'],lang)} | {sign} | {label(u.med,lang)} | {label(u.pers,lang)} | {label(u.v_T,lang)} | {back} | {u.peak:.3f}° |")
    Path(f'records/readings.{lang}.md').write_text('\n'.join(out)+'\n')
    out=['| 配对 | 1301 外角差 | 1303 外角差 | 首超 1° | 首超 10° | 首超 90° | 判读一致 |' if zh else '| Pair | Δ at 1301 | Δ at 1303 | First >1° | First >10° | First >90° | Agreement |','|---|---:|---:|---:|---:|---:|---|']
    for p in f.itertuples():
        aa,bb=p.first.split('_'),p.second.split('_')
        if aa[0]==bb[0]:txt=f'{aa[0]} 96k / 128k'
        elif (aa[0],bb[0]) in [('P','K'),('K','W')]:txt=f'{aa[0]} / {bb[0]} {int(aa[1])//1000}k'
        else:continue
        if zh:txt=txt.replace('control','原引力')
        ok=('是' if zh else 'yes') if p.consistent else ('否' if zh else 'no')
        out.append(f'| {txt} | {p.delta1301:.3g}° | {p.delta1303:.3g}° | {res(p.over1,lang)} | {res(p.over10,lang)} | {res(p.over90,lang)} | {ok} |')
    Path(f'records/pairs.{lang}.md').write_text('\n'.join(out)+'\n')
print('8 complete paths and 16 registered comparisons validated')
