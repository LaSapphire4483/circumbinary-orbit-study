"""Self-contained reading copies. Markdown reports and underlying records live in the ZIP."""
from pathlib import Path
import html,base64,subprocess,re
css="""
*{box-sizing:border-box}body{margin:auto;padding:2rem 5vw 6rem;font:17px/1.8 system-ui,'Noto Sans CJK SC',sans-serif;color:#15324b;max-width:1040px;background:#fbfdfc}h1,h2{line-height:1.3;letter-spacing:-.02em}h1{font-size:clamp(28px,4vw,40px);margin:1rem auto}h2{margin-top:2rem;font-size:1.4rem}strong{color:#006958}a{color:#045982;text-underline-offset:.18em}img{width:100%;height:auto}div.t{overflow:auto}table{min-width:560px;border-spacing:0;text-align:left;width:100%;font-variant-numeric:tabular-nums;font-size:95%}td,th{padding:.4rem .66rem;border-bottom:1px solid #dce8eb;vertical-align:top}th{background:#e6f1f5;font-weight:650;vertical-align:bottom}li{margin:.6em 0}ul,ol{padding-left:1.4rem}aside{border-top:4px solid #0b7765;padding-top:1rem;color:#48647b;font-size:.94rem}h1+p{font-size:1rem;color:#48647b}summary{cursor:pointer}details{margin:8px 0}pre{white-space:pre-wrap;overflow-wrap:anywhere;padding:.7rem;background:#eaf2f4;font-size:.82em}@media print{body{padding:0;font-size:10pt}h2{break-after:avoid}table{break-inside:avoid}details{display:none}}
"""
for lang in ['zh','en']:
    zh=lang=='zh'
    text=Path(f'review.{lang}.md').read_text()
    title=text.splitlines()[0][2:]
    text=text.replace(' · [English](review.en.md) · [复算](README.md)','').replace(' · [中文](review.zh.md) · [Reproduction](README.md)','')
    body=subprocess.check_output(['pandoc','-f','gfm','-t','html5','--wrap=none'],input=text.encode()).decode()
    for name in ['paired','windows']:
        png=f'{name}.{lang}.png'
        body=body.replace('src="'+png+'"','src="data:image/png;base64,'+base64.b64encode(Path(png).read_bytes()).decode()+'"')
    body=re.sub(r'<colgroup>.*?</colgroup>','',body,flags=re.S)
    body=re.sub(r'<table[^>]*>', '<table>', body)
    body=body.replace('<table>','<div class="t"><table>').replace('</table>','</table></div>')
    records={}
    def link(m):
        url,label=m.groups()
        if url.startswith('https://'):return m.group(0)
        assert Path(url).is_file(),url
        key='s'+str(len(records))
        records[key]=url
        return '<a href="#'+key+'">'+label+'</a>'
    body=re.sub(r'<a href="([^"]+)">(.*?)</a>',link,body)
    note=('数据附录 · 长表显示前 20 行，完整记录见压缩包' if zh else 'Appendix · Long tables show 20 rows. See ZIP for full records.')
    footer='<h2>'+note+'</h2>'
    for key,path in records.items():
        v=Path(path).read_text().splitlines()
        if len(v)>21 and (path.endswith('.csv') or path.endswith('.log')):v=v[:21]+['…']
        footer+='<details id="'+key+'"><summary>'+path+'</summary><pre>'+html.escape('\n'.join(v))+'</pre></details>'
    intro=('双星轨道研究 · 第八阶段交叉复核' if zh else 'Circumbinary orbit study · Stage 8 cross-review')
    page=f'<!doctype html><html lang="{lang}"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>{title}</title><style>{css}</style></head><body><aside>{intro} · <a href="https://github.com/LaSapphire4483/circumbinary-orbit-study/blob/46dc5bebedce3ba9c6327e9c1d6049ab0fcd1432/TASK-05-08'+('' if zh else '.en')+'.md">'+('任务书' if zh else 'Brief')+'</a></aside>'+body+footer+'<script>function reveal(){let a=document.getElementById(location.hash.slice(1));if(a&&a.tagName==="DETAILS")a.open=true}addEventListener("hashchange",reveal);reveal()</script></body></html>'
    Path('review.'+lang+'.html').write_text(page)
    assert page.count('src="data:image/png;')==2
