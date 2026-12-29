"""Final, read-only checks for the complete package."""
from pathlib import Path
from base64 import b64decode
from hashlib import sha256
import re,csv,subprocess
def check(path):
    seen=set()
    for r in Path(path).read_text().splitlines():
        h,n=r.split(maxsplit=1);p=Path(n);assert not p.is_absolute() and '..' not in p.parts
        assert p not in seen and sha256(p.read_bytes()).hexdigest()==h,(path,n)
        seen.add(p)
    return seen
for listname in ['registration.sha256','raw.sha256','scored.sha256','diag/raw.sha256','diag/derived.sha256']:print(listname,len(check(listname)))
def rows(p):return list(csv.DictReader(open(p)))
assert len(rows('runs.csv'))==144 and len(rows('clocks.csv'))==128
assert len(rows('diag/end.csv'))==16 and len(list(Path('diag').glob('*.npz')))==8
assert sum(int(r['steps']) for r in rows('runs.csv'))==537600000
assert sum(int(r['steps']) for r in rows('diag/integrity.csv'))==71680000
assert [r['status']for r in rows('verdict.csv')][:5]==['supported']*3+['unresolved']*2
for lang in ['en','zh']:
    md=Path(f'report.{lang}.md').read_text()
    for f in re.findall(r'\]\((.+?)\)',md):assert Path(f).is_file()
    html=Path(f'report.{lang}.html').read_text()
    imgs=[b64decode(s)for s in re.findall(r'src="data:image/png;base64,([^"]+)"',html)]
    assert imgs==[Path('figures/'+name+'.'+lang+'.png').read_bytes()for name in ['restart','directions']]
    for q,a in re.findall(r'download="([^"]+)" href="data:[^"]+?;base64,([^"]+)"',html):
        assert any(b64decode(a)==f.read_bytes()for f in Path('.').rglob(q))
    for c in [r for r in rows('contrasts.csv') if r['window']=='full' and r['contrast'].startswith('source')]:
        assert f"{float(c['can_peak']):.5f}°" in md
    assert '537,600,000' in md and '71,680,000' in md and '0.41878' in md
print('Both reports checked')
if Path('MANIFEST.sha256').is_file():
    keep=check('MANIFEST.sha256')
    assert {p for p in Path('.').rglob('*')if p.is_file() and p.name!='MANIFEST.sha256' and p.suffix not in {'.pyc','.so'}}==keep
    print('File coverage',len(keep))
