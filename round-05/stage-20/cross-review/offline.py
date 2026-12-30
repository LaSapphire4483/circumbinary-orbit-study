from pathlib import Path
from subprocess import check_output
import re,base64,json,html
css="""
*{box-sizing:border-box}
html{background:#e8efef;color:#1c3545;font-family:system-ui,"Noto Sans CJK SC","PingFang SC","Microsoft Yahei",sans-serif}
body{max-width:1020px;margin:0 auto;padding:3em 5.3% 4em;background:#fffefb;border-top:7px solid #086b67;line-height:1.75;font-size:16px}
header{font-weight:600;letter-spacing:.07em;color:#427070;font-size:.85rem}
h1,h2{line-height:1.35;color:#193b54;text-wrap:balance}
h1{font-size:2rem;margin:.6em 0 .85em}h2{font-size:1.48rem;margin:2em 0 .8em;border-top:1px solid #ccdadd;padding-top:1.2em}
h1+p{padding:1em 1.3em;background:#e7f4f1;border-left:4px solid #087972}
strong{color:#124f53}li{margin:.72em 0}ul{padding-left:1.4em}li::marker{color:#0c7472}
a{color:#066963;text-underline-offset:.2em}a[download]{font-size:.925rem}
figure{margin:1.6rem auto}figcaption{color:#4f696c;font-size:.875em;text-align:center}img{width:100%;height:auto}
.scroll{overflow-x:auto}table{font-variant-numeric:tabular-nums;border-collapse:collapse;width:100%;font-size:.91rem;background:white}
th,td{padding:.6em .75em;border-bottom:1px solid #cedbdc;text-align:right;white-space:nowrap}td:first-child,th:first-child{text-align:left}
th{background:#eaf1f2;color:#143854;font-weight:600}
#panel{padding:1.25em 1.15em;background:#eff4f4;border-radius:8px;margin:2em 0 1em}#panel h3{margin:0 0 .6em;font-size:1.16em}
#panel label{font-size:.92rem;display:inline-block;margin:0 .8em .7em 0}
#panel p{font-size:.87em;color:#445e61;margin:.7em 0 .1em}
#panel select{margin:.2em .3em .2em .4em;border:1px solid #8aa4ad;border-radius:4px;background:white;color:#173f4f;padding:.5em .55em;font-size:1em}
#panel table{font-size:.82em}#panel td{padding:.5em}#panel tr:nth-child(even) td{border-bottom:2px solid #b5c9cc}
.below .mark{color:#005a53;background:#deeee8;font-weight:600}.above .mark{color:#953719;background:#fff1e5;font-weight:600}
@media(max-width:680px){body{padding:1.65em 5%;font-size:.98em}h1{font-size:1.53rem}h2{font-size:1.3rem}table{font-size:.87rem}#panel{padding:.8em .6em}}
@media print{body{padding:0;font-size:10pt;max-width:100%;border:none}h2{break-after:avoid}.scroll,figure,#panel,table{break-inside:avoid}#panel{display:none}table{font-size:8pt}a[download]{font-size:8pt}a{color:#446460}}
"""
def embed(match):
    k,x=match.groups()
    p=Path(x);assert len(p.parts)==1 and p.is_file()
    mime={'.csv':'text/csv;charset=utf-8','.md':'text/markdown;charset=utf-8','.png':'image/png'}[p.suffix]
    return (('download="'+p.name+'" ') if k=='href'else '')+k+'="data:'+mime+';base64,'+base64.b64encode(p.read_bytes()).decode()+'"'
def build(lang):
    zh=lang=='zh'
    def word(a,b):return a if zh else b
    def opts(z):return ''.join(f'<option value="{k}">{t}</option>'for k,t in z)
    def field(key,t,z):return f'<label>{t}<select id="{key}">{opts(z)}</select></label>'
    head=word('移除 程序 a b G 残余ρ 长度下界 反向偏差','Removed Code a b G ρ Floor Offset').split()
    panel='<section id="panel" hidden><h3>'+word('按相同条件对照两套程序','Compare matched observations')+'</h3>'
    panel+=field('state',word('历史与起点','History and provider'),[(3,'N96 · N'),(2,'N96 · C'),(1,'C128 · N'),(0,'C128 · C')])
    panel+=field('resolution',word('每段步数','Steps per segment'),[(128000,'128k'),(96000,'96k')])
    panel+=field('window',word('观测','Measurement'),[('late',word('后五段','Final five')),('1740','1740'),('1730','1730'),('full',word('全窗','All segments'))])
    panel+='<div class="scroll"><table><thead><tr>'+''.join('<th>'+x+'</th>'for x in head)+'</tr></thead><tbody id="metrics"></tbody></table></div>'
    panel+='<p id="delta" aria-live="polite"></p><p>'+word('蓝绿色表示残余不超过 2%，橙色表示高于 2%。a、b 为两股长度。窗口内报均方根，夹角按拼接向量计算。','Teal marks residuals at or below 2%, orange above 2%. Lengths a, b and gain use RMS within each window. The angle uses the stacked vectors.')+'</p></section>'
    src=Path(f'review.{lang}.md')
    body=check_output(['pandoc','-f','gfm+raw_html','-t','html5','--wrap=none',str(src)]).decode()
    assert '<!--PANEL-->'in body
    body=re.sub(r'(src|href)="([^"]+)"',embed,body)
    body=body.replace('<table','<div class="scroll"><table').replace('</table>','</table></div>').replace('<!--PANEL-->',panel)
    title=src.read_text().splitlines()[0][2:]
    js=Path('panel.js').read_text()
    rows=Path('panel.json').read_text()
    assert len(json.loads(rows))==192 and '<'not in rows
    text=f'''<!doctype html><html lang="{lang}"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><meta http-equiv="Content-Security-Policy" content="default-src 'none'; img-src data:; style-src 'unsafe-inline'; script-src 'unsafe-inline'"><title>{html.escape(title)}</title><style>{css}</style></head>
<body><header>{word('环双星轨道研究　 /　 第五轮 · 第二十阶段　 /　 私下复核','CIRCUMBINARY ORBITS　 /　 ROUND 05 · STAGE 20　 /　 PRIVATE REVIEW')}</header>{body}
<script>{js}
showGrid({rows},document.getElementById("panel"),{str(zh).lower()})</script></body></html>'''
    Path(f'review.{lang}.html').write_text(text)
    print(lang,len(text),text.count('base64,'))
for l in ('zh','en'):build(l)
