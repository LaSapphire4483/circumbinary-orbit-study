from pathlib import Path
import re,base64
import pandas as pd
def df(k):return pd.read_csv(k+'.csv')
for lang in ['zh','en']:
    body=Path(f'review.{lang}.html').read_text()
    assert '<script' not in body and not re.search('(?:href|src)="(?!data:)',body)
    assert body.count('<table>')==2
    imgs=re.findall(r'src="data:image/png;base64,([^"]+)"',body)
    assert len(imgs)==2
    for n,k in enumerate(['cancel','weak']):
        assert base64.b64decode(imgs[n],validate=True)==Path(f'figures/{k}.{lang}.png').read_bytes()
    files=re.findall('download="([^"]+)" href="data:text/csv;base64,([^"]+)"',body)
    assert len(files)==len(set(f for f,b in files))==21,len(files)
    for f,b in files:assert base64.b64decode(b,validate=True)==Path(f).read_bytes()
    print(lang,len(files),'verified extracts and both figures')
assert len(df('reconciled'))==97
assert len(df('report_fixes'))==8 and df('report_fixes').passes.all()
assert len(df('audit_paths'))==528 and df('audit_paths').through.eq(1740).all()
assert len(df('response'))==len(df('orbital'))==5632
assert len(df('matched'))==2816 and df('matched').query("t in [0,1740]").common.all()
assert df('gates').query('not eligible').groupby('team').size().to_dict()=={'C':9,'N':1}
assert len(df('a_comparison'))==32 and df('a_comparison').E.max()<.2
assert df('superposition').query('t in [0,1740]').groupby(['team','t']).accepted.sum().eq(80).all()
assert (df('clocks17').change.abs()>1e-8).sum()==16 and df('clock_synthetic').cases.sum()==21845
assert df('probes').rows.sum()==864 and df('probes').both_exact.all()
assert df('gradients').rel.max()<2e-14
if Path('replays.csv').exists():
    r=df('replays')
    assert r.edges_exact.all() and r.samples_exact.all() and r.max_abs.max()==0
    assert r.groupby('team').segments.sum().to_dict()=={'C':416,'N':416}
    assert r.groupby('team').steps.sum().eq(46592000).all() and len(r)==528
    print('Replays verified')
