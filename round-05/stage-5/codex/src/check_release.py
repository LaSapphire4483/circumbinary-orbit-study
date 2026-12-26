"""Consistency checks on released tables without trajectory reintegration."""
import numpy as np,pandas as pd,json,hashlib
from pathlib import Path
r=Path('results')
for manifest in ('prereg','code','reduction','burst','extension'):
    for row in Path(manifest+'.sha256').read_text().splitlines():
        h,k=row.split(maxsplit=1)
        if manifest=='reduction' and k=='notes/extra.md':k='notes/extra.kepler.md'
        assert hashlib.sha256(Path(k).read_bytes()).hexdigest()==h, k
assert Path('notes/extra.md').read_text().startswith(Path('notes/extra.kepler.md').read_text())
for f in r.glob('*.npz'):
    with np.load(f,allow_pickle=False) as z:
        assert z['status']=='finished' and z['states'].shape==(1501,6,4)
        assert np.isfinite(z['states']).all() and np.isfinite(z['offsets_after']).all()
        assert np.all(np.diff(z['t'])>0)
        assert np.isfinite(z['norms_before']).all()
        i=np.arange(1,1501)[:,None]
        assert np.array_equal(np.isfinite(z['logs']), (i%z['lag']==0)|(i==1500))
a=pd.read_csv(r/'analytic_reset.csv')
assert len(a)==8 and np.max(abs(a.stable_offset-a.exact_finite))<2e-11
x=pd.read_csv(r/'offsets.csv').query('case=="kepler" and lag in [6,32]')
decision=json.loads((r/'decision.json').read_text())
assert ((x.offset_abs_error < x.ordinary_abs_error/10).sum()>=3)==decision['Q2']
if decision['advance']:
    assert len(list(r.glob('*.npz')))==8
    E=pd.read_csv(r/'ext_events.csv')
    assert len(E)==16 and E.groupby(['phase','case','sign']).size().eq(2).all()
    assert len(pd.read_csv(r/'ext_groups.csv'))==4800
    assert len(pd.read_csv(r/'ext_rates.csv'))==6
assert len(pd.read_csv(r/'burst.csv'))==312
for lang in ['zh','en']:
    assert Path(f'report.{lang}.md').exists()
    for f in ['offsets','phases']:
        assert (r/f'{f}.{lang}.png').stat().st_size>5000
print('Checks passed for archives, schedules, measurements, table counts, figures and both reports.')
