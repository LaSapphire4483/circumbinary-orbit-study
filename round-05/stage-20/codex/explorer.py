"""Offline time scrubber. Only saved native samples are selectable."""
import json,numpy as np,csv
from pathlib import Path
def panel(zh):
    tr=lambda a,b:a if zh else b
    n=128000
    with np.load('raw/pair_3_128000.npz')as z:x=z['native'][:n*6//100+1]
    A=x[:,4:8];B=x[:,8:12];D=x[:,12:16]
    mag=lambda x:np.linalg.norm(x,axis=1)
    a,b=mag(A),mag(B)
    g=mag(D);L=(a-b)**2;Q=a*b*mag(A/a[:,None]+B/b[:,None])**2
    ts=np.arange(len(x))+n*23//100
    br=np.flatnonzero((a-b)[:-1]*(a-b)[1:]<0);assert len(br)==1
    days=(np.arange(len(x))-br[0]-.5)*15.496846586151104*365.25/n
    mask=(days>=-7)&(days<=49)
    indices=np.flatnonzero(mask);sel=days[mask]
    rows=np.column_stack((sel,g[mask]*1000,L[mask]*1e8,Q[mask]*1e8,1729+ts[mask]/n))
    with open('features.csv')as f:
        lookup={r['role']:int(r['i']) for r in csv.DictReader(f) if r['center']=='3'and r['rate']=='128000'}
    buttons=[('closest',tr('最近谷','Nearest trough')),('minQbetween',tr('方向项最低','Lowest Q between')),('peak',tr('中间峰','Peak')),('minimum',tr('主谷','Deepest trough'))]
    text=''.join('<button type="button" value="'+str(lookup[a]-int(ts[indices[0]]))+'">'+b+'</button>'for a,b in buttons)
    payload=json.dumps(rows.round(12).tolist(),separators=(',',':'))
    return f'''<section id="lab" hidden aria-labelledby="guide">
<h3 id="guide">{tr('沿轨道逐步查看','Follow the orbit one step at a time')}</h3>
<p>{tr('选择一个位置或滑动时间。条形图按 L 和 Q 在合成响应平方中的占比分配。','Choose a feature or move the time slider. The bar shows the shares of L and Q in the squared combined response.')}</p>
<div class="actions">{text}</div>
<label for="scrub">{tr('距等长夹区中点的天数','Days from the bracket midpoint')} <output id="day"></output></label>
<input type="range" id="scrub" min="0" max="{len(rows)-1}" value="{lookup['minimum']-int(ts[indices[0]])}" step="1">
<div class="labels"><div>{tr('段时刻','Epoch')}<b id="epoch"></b></div><div>1000 G<b id="gain"></b></div><div>10⁸ L<b id="lengthsq"></b></div><div>10⁸ Q<b id="orient"></b></div></div>
<div class="track"><div id="portion"></div></div>
<div class="legend"><span>{tr('长度差','Length')} <b id="lp"></b></span><span>{tr('方向','Orientation')} <b id="qp"></b></span></div>
<small>{tr('每一步约 63.7 分钟。只读实际积分样本。','Native samples only, spaced by about 63.7 minutes.')}</small>
</section>
<script>
const points={payload};
const el=id=>document.getElementById(id);
const slider=el("scrub");
function show(i){{
 const [t,g,l,q,y]=points[i];
 const u=l/(l+q)*100;
 slider.value=String(i);
 el("day").textContent=t.toFixed(3);
 el("epoch").textContent=y.toFixed(8);
 el("gain").textContent=g.toFixed(5);
 el("lengthsq").textContent=l.toFixed(5);
 el("orient").textContent=q.toFixed(5);
 el("portion").style.width=u+"%";
 el("lp").textContent=u.toFixed(2)+"%";
 el("qp").textContent=(100-u).toFixed(2)+"%";
}}
slider.addEventListener("input",()=>show(+slider.value));
document.querySelectorAll("#lab button").forEach(b=>b.addEventListener("click",()=>show(+b.value)));
show(+slider.value);
el("lab").hidden=false;
</script>'''
css_panel="""
#lab{margin:1em 0 2em;border-radius:10px;padding:1.4em;background:#f0f6f6;color:#19384d}
#lab h3{margin:0;font-size:1.12em}#lab p{font-size:.93em}
#lab button{border:1px solid #688390;background:white;padding:.36em .78em;border-radius:5px;color:#163851;font:inherit;font-size:.91em;cursor:pointer}
#lab button:hover,#lab button:focus-visible{background:#153852;color:white}
#lab .actions,#lab .legend{display:flex;flex-wrap:wrap;gap:.5em;margin:.35em 0 .95em}
#lab .legend{justify-content:space-between;font-size:.95em;color:#006860}
#lab .legend span:first-child{color:#a83a1b}
#lab output{font-weight:700;padding-left:.45em}
#lab .labels{display:grid;gap:.9em;grid-template-columns:1.5fr 1fr 1fr 1fr;font-variant-numeric:tabular-nums}
#lab .labels b{display:block;font-size:1.13em}
#scrub{width:100%;display:block;accent-color:#026456;margin:.6em 0 1.2em}
#lab .track{height:.82em;background:#007169;border-radius:6px;overflow:hidden;margin:1em 0 .4em}
#portion{height:100%;background:#b44726}#lab small{color:#39586b}
@media(max-width:620px){#lab .labels{grid-template-columns:1fr 1fr;font-size:.85em}#lab{padding:1em}}
@media print{#lab{display:none}}
"""
