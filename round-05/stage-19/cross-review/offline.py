from base64 import b64encode
from pathlib import Path
from subprocess import check_output
import re
from interactive import styles,panel
css="""
*{box-sizing:border-box}html{background:#eef3f5;color:#153040;font-family:system-ui,-apple-system,BlinkMacSystemFont,"Noto Sans CJK SC","Microsoft YaHei",sans-serif}
body{margin:0 auto;padding:3em 6% 5em;background:#fffefa;max-width:990px;border-top:7px solid #006d84;font-size:16px;line-height:1.83;overflow-wrap:anywhere}
h1,h2{line-height:1.4;color:#123249;text-wrap:balance}h1{font-size:1.85em;margin:0 0 .8em}h2{border-top:1px solid #c8d8db;font-size:1.38em;margin:2em 0 .7em;padding-top:1.25em}
h1+p{border-left:4px solid #058394;background:#e5f4f3;padding:1em 1.3em;margin:1.2em 0 1.6em}strong{color:#085262}figure{margin:1.6em 0}img{display:block;width:100%;height:auto;border:1px solid #dce3e3}figcaption{font-size:.84em;color:#375569;text-align:center}p{margin:.9em 0}
ol,ul{padding-left:1.6em}li{margin:.65em 0;padding-left:.25em}li::marker{color:#006d84;font-weight:bold}table{display:block;overflow-x:auto;border-collapse:collapse;margin:1.3em auto;font-size:.9em;width:100%;font-variant-numeric:tabular-nums}th,td{padding:.7em .85em;text-align:left;vertical-align:top;border-bottom:1px solid #d5e2e5}th{background:#153d54;color:white}tbody tr:nth-child(even){background:#edf5f5}footer{font-size:.84em;color:#45626d;border-top:1px solid #d7e6e7;margin-top:2.8em;padding-top:1em}
@media(max-width:680px){body{font-size:15px;padding:2em 5%}h1{font-size:1.55em}th,td{padding:.46em .35em}table{font-size:.81em}h2{font-size:1.23em}}@media print{body{padding:0;border:0;font-size:10pt}figure,table,tr{break-inside:avoid}h1,h2{break-after:avoid}th{color:#123249}html,body{background:#fff}}
"""
for language in ['zh','en']:
    zh=language=='zh'
    src=Path('review.'+language+'.md')
    body=check_output(['pandoc','-f','gfm','-t','html5','--wrap=none',str(src)]).decode()
    def embed(match):
        attr,f=match.groups()
        p=Path(f);assert not p.is_absolute() and '..' not in p.parts and p.is_file()
        mime={'.png':'image/png','.csv':'text/csv','.md':'text/markdown'}[p.suffix]
        link='data:'+mime+';base64,'+b64encode(p.read_bytes()).decode()
        return (('download="'+p.name+'" ')if attr=='href' else '')+attr+'="'+link+'"'
    body=re.sub(r'(src|href)="([^"]+)"',embed,body)
    assert body.count('src="data:image/png')==2 and body.count('download="')>=15
    title='第十九阶段 · 双方交叉复核' if zh else 'Stage 19 · Cross-review'
    h=body.split('<h2')
    assert len(h)==7
    h[4]+=panel(zh)
    body='<h2'.join(h)
    doc='<!doctype html><html lang="'+('zh-Hans' if zh else 'en')+'"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>'+title+'</title><style>'+css+styles+'</style></head><body><main>'+body+'</main></body></html>'
    src.with_suffix('.html').write_text(doc)
