"""Generate two standalone offline documents from the recorded Markdown and samples."""
from pathlib import Path
import re,base64,subprocess,html,json,csv
style="""
*{box-sizing:border-box}html{background:#e9efef;color:#1b354a;font-family:system-ui,"Noto Sans CJK SC","PingFang SC",sans-serif}
body{max-width:1020px;margin:auto;padding:3em 6% 4em;background:#fffefb;border-top:7px solid #0c716d;line-height:1.75;font-size:16px}
header{font-size:.83em;color:#427272;font-weight:650;letter-spacing:.06em}
h1,h2{line-height:1.35;text-wrap:balance}h1{font-size:1.96em}h2{font-size:1.42em;margin-top:1.7em;padding-top:1em;border-top:1px solid #c7d6d4}
h1+p{background:#e7f4f0;padding:1em 1.2em;border-left:4px solid #067269}a,strong{color:#06585a}a{text-underline-offset:.2em;font-size:.94em}li{margin:.62em 0}
figure{margin:1.3em auto}img{width:100%;height:auto}figcaption{font-size:.9em;text-align:center;color:#526c73}
.scroll{overflow-x:auto}table{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums;font-size:.91em;background:white}
th,td{padding:.58em .72em;border-bottom:1px solid #d1dede;text-align:right;white-space:nowrap}thead{background:#e8f0f1}th:first-child,td:first-child{text-align:left}
#panel{padding:1.35em;background:#f1f5f3;border-radius:10px;margin:1.5em 0}#panel h3{margin:0 0 .52em}#panel p{font-size:.89em}
label{display:inline-block;font-size:.9rem}select,button{margin:.35em .75em .5em .38em;color:#173d4d;background:white;border:1px solid #91acb5;padding:.4em .58em;border-radius:5px;font:inherit}button{cursor:pointer}output{display:inline-block;min-width:6em;font-variant-numeric:tabular-nums}input{width:45%;accent-color:#00766c;vertical-align:middle}.near{color:#00554f;background:#d2efe8}.far{color:#8b371b;background:#ffebe1}
@media(max-width:680px){body{padding:1.5em 5%;font-size:.96em}h1{font-size:1.6rem}h2{font-size:1.31rem}table{font-size:.84rem}#panel{padding:.78em}}
@media print{body{padding:0;border:0;font-size:10pt}#panel{display:none}figure,.scroll,h2{break-inside:avoid}h2{break-after:avoid}table{font-size:8pt}}
"""
def embed(m):
    key,name=m.groups()
    p=Path(name);assert not p.is_absolute()and '..'not in p.parts and p.is_file()
    mime={'.png':'image/png','.md':'text/markdown','.csv':'text/csv','.log':'text/plain','.txt':'text/plain'}[p.suffix]
    return ('download="'+p.name+'" 'if key=='href'else '')+key+'="data:'+mime+';base64,'+base64.b64encode(p.read_bytes()).decode()+'"'
weights=list(csv.DictReader(open('supplement/weights.csv')))
good={(r['id'],r['window'],r['arm']) for r in csv.DictReader(open('tests/paired.csv')) if r['kind']=='carry' and r['usable']=='True'}
entries=list(dict.fromkeys(r['id']for r in weights))
jsdata=[{k:(x[k]if k in ('id','arm','window')else float(x[k])) for k in ('id','n','window','arm','alpha','s','R','ratio','rho')}for x in weights if x['arm'].startswith('r') and (x['id'],x['window'],x['arm']) in good]
jsdata.sort(key=lambda d:d['arm'])
for lang in ['zh','en']:
    def msg(c,e):return c if lang=='zh'else e
    def field(k,title,opt):
        return '<label>'+title+'<select id="'+k+'">'+''.join(f'<option value="{x}">{y}</option>'for x,y in opt)+'</select></label>'
    panel='<section id="panel" hidden><h3>'+msg('探索性对照 · 只改变初始法向权重','Exploratory control · change only the initial normal weight')+'</h3>'
    tags=dict(ref=msg('原相位','reference'),w=msg('近心点','periapsis'))
    def cap(x):
        j,p=x.split('_')
        suffix={'mS-':'M −0.01°','mS+':'M +0.01°','mL-':'M −9°','mL+':'M +9°','w-':'ϖ −45°','w+':'ϖ +45°','ref':tags['ref']}[p]
        return ['C128 · C','C128 · N','N96 · C','N96 · N'][int(j[1])]+' / '+suffix
    panel+=field('state',msg('起点','Start'),[(k,cap(k))for k in sorted(entries,key=lambda x:(x!='j3_ref',x))])
    panel+=field('window',msg('观测','Window'),[('late',msg('后五段','Late')),('1740','1740'),('1730','1730'),('full',msg('全窗','Full'))])
    panel+=field('steps',msg('每段步数','Steps'),[(128000,'128k'),(96000,'96k')])
    panel+='<div><input aria-label="α" id="ratio" type="range" min="5" max="250" value="100"><output id="weight"></output><button id="reset">'+msg('还原','Reset')+'</button></div>'
    lab=msg(['移除量','原残余','调整后残余','等长所需倍数','最小可达残余'],['Removed','Original ρ','Adjusted ρ','Equal-length factor','Lowest ρ'])
    panel+='<div class="scroll"><table><thead><tr>'+''.join('<th>'+t+'</th>'for t in lab)+'</tr></thead><tbody id="body" aria-live="polite"></tbody></table></div>'
    panel+='<p>'+msg('只显示两档可配对的样本。每个强度独立计算。青色表示达到 2% 门槛，橙色表示高于门槛。滑块只改变微扰方向，固定已积分的轨道和变分阵。','Only qualified pairs are shown. Teal indicates ρ≤2%, orange above 2%. The slider varies the perturbation weights on the recorded map independently for each removal strength. The underlying orbits stay fixed.')+'</p></section>'
    src=Path(f'report.{lang}.md')
    body=subprocess.check_output(['pandoc','-f','gfm+raw_html','-t','html5','--wrap=none',str(src)]).decode()
    assert '<!--PANEL-->'in body
    body=re.sub(r'(src|href)="([^"]+)"',embed,body)
    body=body.replace('<table','<div class="scroll"><table').replace('</table>','</table></div>').replace('<!--PANEL-->',panel)
    title=html.escape(src.read_text().splitlines()[0][2:])
    htmltext=f'''<!doctype html><html lang="{lang}"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><meta http-equiv="Content-Security-Policy" content="default-src 'none'; img-src data:; style-src 'unsafe-inline'; script-src 'unsafe-inline'"><title>{title}</title><style>{style}</style></head>
<body><header>{msg('环双星轨道研究　 /　 第五轮 · 第二十一阶段　 /　 独立研究','CIRCUMBINARY ORBITS　 /　 ROUND 05 · STAGE 21　 /　 INDEPENDENT STUDY')}</header>{body}
<script>{Path('panel.js').read_text()}
panel({json.dumps(jsdata,separators=(',',':'),allow_nan=False)}, document.getElementById('panel'),{str(lang=='zh').lower()})</script></body></html>'''
    Path(f'report.{lang}.html').write_text(htmltext)
    print(lang,len(jsdata),htmltext.count('base64,'))
