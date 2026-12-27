"""Check original Stage 10 manifests, cross-pairing and report data in an extracted review."""
from pathlib import Path
import pandas as pd
import hashlib
import numpy as np
def check(path,root):
    n=0
    for line in Path(path).read_text().splitlines():
        hs,rel=line.split('  ',1)
        p=(Path(root)/rel).resolve()
        assert p.is_relative_to(Path(root).resolve())
        assert hashlib.sha256(p.read_bytes()).hexdigest()==hs,rel
        n+=1
    print(path,n,'OK')
def frozen():
    for name in ['first.sha256','inputs.sha256','MANIFEST.sha256']:check('../codex/'+name,'../codex')
    for name in ['seal_p1_prereg.txt','seal_p1_final.txt','seal_p2_prereg.txt','seal_final.txt']:check('../neon/'+name,'../../..')
    for path in [*Path('src').glob('*'),*Path('inputs').glob('*')]:
        if path.suffix=='.so' or path.is_dir():continue
        assert path.read_bytes()==(Path('../codex')/path).read_bytes()
    for row in Path('supplements/before.sha256').read_text().splitlines():
        hs,rel=row.split('  ',1)
        if rel=='postcheck.py':rel='supplements/original.py'
        assert hashlib.sha256(Path(rel).read_bytes()).hexdigest()==hs
    print('Source and input copies verified')
def pairs():
    a=pd.read_csv('audit.csv',dtype={'setting':str})
    b=pd.read_csv('paired-stage10.csv',dtype={'codex_n':str})
    assert len(b)==360 and len(a)==104
    x=a.set_index(['team','start','arm','setting'])
    for u in b.itertuples():
        c=x.loc['Codex',u.start,u.arm,u.codex_n]; n=x.loc['Neon',u.start,u.arm,u.neon_setting]
        cut=min(n.stop,c.stop)-{'raw':0,'med':1,'velocity':0,'persist':2}[u.clock]
        j,k=n[u.clock],c[u.clock]
        ok=lambda v: 0<=v<=cut
        if ok(j) and ok(k): r,d='observed',j-k
        elif ok(j): r,d='strict_upper',j-cut
        elif ok(k): r,d='strict_lower',cut-k
        else: r,d='unresolved',np.nan
        assert u.cut==cut and r==u.relation and (np.isnan(d) and np.isnan(u.delta_edges) or d==u.delta_edges)
    print('Verified',len(b),'pairs over 4 clocks')
    z=a[(a.team=='Neon')&(a.start==1300)&(~a.arm.str.startswith(('m','w')))]
    print('Velocity-angle difference above 2.13 deg in',sum(z.max_velocity_angle_diff_deg>2.13),'of',len(z))
    print('Indicator counts',a[['returns','v_returns','guard']].sum().to_dict())
    print('Earliest end',a.stop.min(),'clock discrepancies',sum(a[['raw','med','persist','velocity','v_persist']].nunique(axis=1)!=1))
    assert len(a[a.team=='post'])==16 and len(a[a.team=='Codex'])==34 and len(a[a.team=='Neon'])==54
    assert set(a.direction).issubset({0,-1})
    print('Post-exchange records',a[a.team=='post'][['arm','setting','raw','stop']].to_string(index=False))
if __name__=='__main__':
    frozen()
    if Path('supplements/events.csv').exists():pairs()
