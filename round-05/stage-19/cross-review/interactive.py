"""Offline algebraic explorer for the fixed late-window response, with no requests or storage."""
import csv,json,math
def panel(zh):
    from pathlib import Path
    with Path('B_splits.csv').open() as f:
        pairs=[r for r in csv.DictReader(f)if r['team']=='C' and r['n']=='128000']
    data=[]
    for j in range(4):
        d=[r for r in pairs if int(r['center'])==j]
        assert [x['model'] for x in d]==['Y','Yminus10']
        grid=[]
        for r in d:
            c0,opt,best=map(float,(r['c0'],r['late'],r['best']))
            ell=math.sqrt(1-best*best)/opt
            assert abs(math.hypot(best,ell*(c0-opt))-float(r['original']))<1e-10
            grid.append([opt,best,ell])
        data.append([c0,grid])
    def tx(a,b):return a if zh else b
    t=tx('自己试一试法向权重','Explore the normal weight')
    s=tx('拖动滑块，观察后五段抵消了多少。用 Codex 128k 封存的线性响应计算，无需重跑轨道。','Move the slider to see late cancellation. This uses the archived Codex 128k linear responses without new integrations.')
    sel=tx('历史与起点','History and start')
    reset=tx('恢复原值','Reset weight')
    o=tx('后段最优','late optimum')
    slider=tx('法向权重','Normal weight')
    labels=[tx('达到 98%','Meets 98%'),tx('低于 98%','Below 98%')]
    html=f'''<section id="sandbox" hidden aria-labelledby="exTitle"><h3 id="exTitle">{t}</h3><p>{s}</p>
<label>{sel} <select id="pick"><option>C128 · C</option><option>C128 · N</option><option selected>N96 · C</option><option>N96 · N</option></select></label>
<div><label for="weight">{slider} c</label> <output id="val" for="weight"></output></div>
<input id="weight" type="range" min="4000" max="7200" step="1" value="5048"><div class="buttons"><button id="reset">{reset}</button><button id="oy">Y {o}</button><button id="oo">Y−10 {o}</button></div>
<div id="items" aria-live="polite"><div><b>Y</b> <output id="m0"></output></div><div><b>Y−10</b> <output id="m1"></output></div></div></section>'''
    js='''<script>(()=>{
const data=DATA, tag=TAGS;
const by=id=>document.getElementById(id), slider=by("weight"), pick=by("pick");
function draw(c){
 const rows=data[pick.selectedIndex][1];
 by('val').textContent=c.toFixed(8);
 slider.value=String(Math.round(c*1e7));
 rows.forEach(([opt,best,ell],i)=>{
 const rho=Math.hypot(best,ell*(c-opt))/(1+c*ell);
 const v=by("m"+i);
 v.textContent=((1-rho)*100).toFixed(3)+"%   ·   "+tag[rho<=.02?0:1];
 v.style.color=rho<=.02?"#006652":"#ad3a1a";
 });
}
function reset(){
 const a=pick.selectedIndex, v=a<2?[235000,267000]:[4000,7200];
 slider.min=String(v[0]);slider.max=String(v[1]);draw(data[a][0]);
}
slider.oninput=()=>draw(Number(slider.value)/1e7);
pick.onchange=reset;
by("reset").onclick=reset;
by("oy").onclick=()=>draw(data[pick.selectedIndex][1][0][0]);
by("oo").onclick=()=>draw(data[pick.selectedIndex][1][1][0]);
reset();by("sandbox").hidden=false;
})();</script>'''.replace('DATA',json.dumps(data)).replace('TAGS',json.dumps(labels,ensure_ascii=False))
    return html+js
styles="""
#sandbox{background:#edf6f5;padding:1.1em 1.4em;border-radius:10px;border:1px solid #bfd9d7;margin:1.4em 0}
#sandbox h3{margin-top:0;margin-bottom:.4em}#sandbox button,#sandbox select{font:inherit;font-size:.92em;background:white;color:#11525b;padding:.25em .7em;border:1px solid #8baeb3;border-radius:5px;cursor:pointer}#sandbox button:hover{background:#d3e9e7}#weight{width:100%;accent-color:#006d74;cursor:pointer}#val{font-variant-numeric:tabular-nums;font-weight:700}#sandbox label{display:inline-block;margin:.2em .4em .3em 0}#items,.buttons{display:flex;gap:.7em;flex-wrap:wrap;margin:.65em 0}#items div{background:#fff;border-radius:5px;padding:.55em;flex:1 0 12em;font-variant-numeric:tabular-nums}#items b{display:block}#items output{font-weight:600} @media print{#sandbox{display:none}}
"""
