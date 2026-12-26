"""Optional offline single-file readers. Markdown is the source of record."""
from pathlib import Path
import os,base64,html,re,subprocess
os.chdir(Path(__file__).resolve().parent)
root='https://github.com/LaSapphire4483/circumbinary-orbit-study/blob/2ae2ced14993bcd4bc37b6f17391f840b7828ae5/round-05/stage-6/neon/'
css="""
*{box-sizing:border-box}body{margin:auto;padding:2rem 5vw 6rem;font:17px/1.83 system-ui,'Noto Sans CJK SC',sans-serif;color:#15324b;max-width:1030px;background:#fbfdfc}h1,h2{line-height:1.37;letter-spacing:-.02em}h1{font-size:clamp(27px,4vw,42px);margin:1rem auto}h2{margin-top:2.35rem;font-size:1.43rem}strong{color:#006958}a{color:#045982;text-underline-offset:.18em}figure{margin:1.7rem 0}img{width:100%;height:auto}figcaption{display:none}div.t{overflow:auto}table{border-spacing:0;text-align:left;width:100%;font-variant-numeric:tabular-nums;font-size:95%}td,th{padding:.4rem .7rem;border-bottom:1px solid #dce8eb;white-space:nowrap}th{background:#e6f1f5;font-weight:650}li{margin:.55em 0}ul,ol{padding-left:1.4rem}aside{border-top:4px solid #0b7765;padding-top:1rem;color:#48647b;font-size:.95rem}h1+p{font-size:1rem;color:#48647b}summary{cursor:pointer}details{margin:8px 0}pre{white-space:pre-wrap;overflow-wrap:anywhere;padding:.7rem;background:#eaf2f4;font-size:.8em}@media print{body{padding:0;font-size:10pt}h2{break-after:avoid}figure,table{break-inside:avoid}details{display:none}}
"""
for lang in ('zh','en'):
    text=Path('review.'+lang+'.md').read_text()
    title=text.splitlines()[0][2:]
    text=text.replace(' · [English](review.en.md) · [复算说明](README.md)','').replace(' · [中文](review.zh.md) · [Reproduction](README.md)','')
    body=subprocess.check_output(['pandoc','-f','gfm','-t','html5','--wrap=none'],input=text.encode()).decode()
    png='delay.'+lang+'.png'
    body=body.replace('src="'+png+'"','src="data:image/png;base64,'+base64.b64encode(Path(png).read_bytes()).decode()+'"')
    body=body.replace('<table>','<div class="t"><table>').replace('</table>','</table></div>')
    details={}
    def sub(m):
        p,label=m.groups()
        if p.startswith('https:'):return m.group(0)
        assert Path(p).is_file(),p
        if p.startswith('../neon/'):return '<a href="'+root+p[8:]+'">'+label+'</a>'
        if p.startswith('../codex/'):return label
        key='e'+str(len(details))
        details[key]=p
        return '<a href="#'+key+'">'+label+'</a>'
    body=re.sub(r'<a href="([^"]+)">(.*?)</a>',sub,body)
    tail='<h2>'+('附录 · 关键数据' if lang=='zh' else 'Appendix · Selected records')+'</h2>'
    for key,path in details.items():
        rows=Path(path).read_text().splitlines()
        tail+=f'<details id="{key}"><summary>{path}</summary><pre>'+html.escape('\n'.join(rows[:28]))+('\n… ('+str(len(rows)-1)+' rows)' if len(rows)>28 else '')+'</pre></details>'
    intro=('双星轨道研究 · 第五轮 / 第六阶段' if lang=='zh' else 'Circumbinary orbit study · Round 5 / Stage 6')
    note=('长表仅列前 27 行，完整数据、两方报告和代码见压缩包。' if lang=='zh' else 'Long tables show the first 27 rows. The ZIP includes the complete tables, source and both studies.')
    page=f'<!doctype html><html lang="{lang}"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>{title}</title><style>{css}</style><body><aside>{intro} · <a href="{root}report.{lang}.md">Neon 2ae2ced</a></aside>'+body+'<p>'+note+'</p>'+tail+'</body></html>'
    Path('review.'+lang+'.html').write_text(page)
    assert 'src="data:image/png;' in page
