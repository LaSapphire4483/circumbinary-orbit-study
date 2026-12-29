from base import *
import re,subprocess
peaks=read('A-peaks.csv');ps=peaks.query('team=="N" and arm!="F"')
out=[]
for lang in ('zh','en'):
    f=N/'corrections'/f'stage14.report.{lang}.md';o=OLD/f'report.{lang}.md'
    d=subprocess.run(['diff','-u',o,f],capture_output=True)
    assert d.returncode==1 and d.stdout.splitlines()[2:]==f.with_suffix('.diff').read_bytes().splitlines()[2:]
    urls=re.findall(r'\]\((?!https?://)([^)]+)\)',f.read_text());assert all((f.parent/u.split('#')[0]).is_file() for u in urls)
    print(lang,'links',len(urls),'exact patch')
    assert all(s in f.read_text()for s in ['0.0310','0.1283','1409','103°'])
    for row in ps.itertuples():
        def val(file):
            rec=next(x for x in file.read_text().splitlines() if x.startswith(f'| {row.n:,} | '+chr(96)+arms[row.arm]+chr(96)+' |'))
            return float(rec.split('|')[8].strip().strip(chr(96)))
        new=val(f);old=val(o)
        assert new==round(row.delta,3) and new!=old
        out.append(dict(lang=lang,arm=row.arm,n=row.n,old=old,revised=new,independent=row.delta,edge=row.edge))
assert len(out)==12
write('A-corrections',out)
