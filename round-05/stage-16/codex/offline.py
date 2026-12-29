"""Self-contained bilingual reading copies with local data tables."""
from pathlib import Path
import base64,subprocess,html,re,json,csv
css="""
*{box-sizing:border-box}body{margin:auto;padding:2.6rem max(4vw,16px) 5rem;max-width:1080px;background:#fdfdfb;color:#18354b;font:17px/1.82 system-ui,'Noto Sans CJK SC',sans-serif}h1,h2{line-height:1.35;letter-spacing:-.015em}h1{font-size:clamp(29px,4vw,42px)}h2{margin:2.3rem auto 1rem;font-size:1.44rem}strong{color:#006958}a{color:#005b85;text-underline-offset:.18em}img{width:100%;height:auto}div.t{overflow:auto}table{border-spacing:0;text-align:left;font-size:94%;font-variant-numeric:tabular-nums;width:100%}td,th{padding:.43rem .67rem;white-space:nowrap;border-bottom:1px solid #dce8eb}th{font-weight:600;background:#e8f1f5;position:sticky;top:0}li{margin:.6em 0}ol,ul{padding-left:1.5rem}aside{border-top:5px solid #007766;padding-top:1.15rem;color:#456278;font-size:1rem}h1+p{color:#546f80;font-size:1rem}summary{color:#0a5c74;cursor:pointer;padding:.42rem 0}details{margin:6px 0}details .t{max-height:70vh;font-size:14px}pre{white-space:pre-wrap;overflow-wrap:anywhere;padding:.65rem;background:#eff5f5;font-size:.8em}blockquote{margin:1rem 0;background:#eff5f4;padding:.1rem .95rem;border-left:4px solid #007766}@media print{body{padding:0;font-size:10pt}h2{break-after:avoid}table{break-inside:avoid}details{display:none}}
"""
for lang in ('zh','en'):
    zh=lang=='zh'
    text=Path('report.'+lang+'.md').read_text()
    title=html.escape(text.splitlines()[0][2:])
    text=re.sub('　[|]　\\[(中文|English)\\].*','',text)
    body=subprocess.check_output(['pandoc','-f','gfm','-t','html5','--wrap=none'],input=text.encode()).decode()
    for name in ['sampling','comparison','gains']:
        asset='figures/'+name+'.'+lang+'.png'
        body=body.replace('src="'+asset+'"','src="data:image/png;base64,'+base64.b64encode(Path(asset).read_bytes()).decode()+'"')
    body=re.sub('<colgroup>.*?</colgroup>','',body,flags=re.S)
    body=re.sub('<table[^>]*>','<div class="t"><table>',body).replace('</table>','</table></div>')
    records={}
    def link(m):
        url,label=m.groups()
        if url.startswith('https://'):return m.group(0)
        assert Path(url).is_file(),url
        key='r'+str(len(records))
        records[key]=(url,label)
        return '<a href="#'+key+'">'+label+'</a>'
    body=re.sub(r'<a href="([^"]+)">(.*?)</a>',link,body)
    footer='<h2>'+('研究数据' if zh else 'Research data')+'</h2>'
    for key,(url,label) in records.items():
        footer+='<details id="'+key+'"><summary>'+label+' · '+html.escape(Path(url).name)+'</summary>'
        if url.endswith('.csv'):
            with open(url,encoding='utf8') as fp:rows=list(csv.reader(fp))
            parts=[]
            for i,row in enumerate(rows):
                k='th' if i==0 else 'td'
                parts.append('<tr>'+''.join('<'+k+'>'+html.escape(v)+'</'+k+'>' for v in row)+'</tr>')
            footer+='<div class="t"><table>'+''.join(parts)+'</table></div>'
        else:footer+='<pre>'+html.escape(Path(url).read_text())+'</pre>'
        footer+='</details>'
    badge='环双星轨道研究　/　第十六阶段独立研究' if zh else 'Circumbinary orbit study　/　Independent Stage 16 study'
    page='<!doctype html><html lang="'+lang+'"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>'+title+'</title><style>'+css+'</style></head><body><aside>'+badge+'</aside>'+body+footer+'<script>function reveal(){let a=document.getElementById(location.hash.slice(1));if(a&&a.tagName==="DETAILS"){a.open=true;a.scrollIntoView()}}addEventListener("hashchange",reveal);reveal()</script></body></html>'
    assert page.count('src="data:image/png;')==3 and 'href="report.en.md"' not in page and 'href="report.zh.md"' not in page
    Path('report.'+lang+'.html').write_text(page)
