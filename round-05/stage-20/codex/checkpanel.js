const fs=require('fs'),vm=require('vm'),assert=require('assert');
for (const lang of ['zh','en']){
 const src=fs.readFileSync('report.'+lang+'.html','utf8');
 const nodes={};
 function element(value){return {style:{},value,addEventListener(what,callback){this[what]=callback}}}
 for(const m of src.matchAll(/id="([a-z]+)"/g)){nodes[m[1]]=element('')}
 const buttons=[...src.matchAll(/button type="button" value="([0-9]+)"/g)].map(m=>element(m[1]));
 assert.equal(buttons.length,4);
 const slider=nodes.scrub;
 const [hi,initial]=src.match(/id="scrub" min="0" max="([0-9]+)" value="([0-9]+)"/).slice(1).map(Number);
 slider.value=initial;
 const code=src.match(/<script>([\s\S]*?)<\/script>/)[1];
 vm.runInNewContext(code,{document:{getElementById:id=>nodes[id],querySelectorAll:()=>buttons}});
 assert.equal(nodes.lab.hidden,false);
 assert.equal(nodes.gain.textContent,'0.30411');
 const expected=[.38738,1.223,1.23671,.30411];
 buttons.forEach((b,i)=>{b.click();assert(Math.abs(+nodes.gain.textContent-expected[i])<.001)});
 for (let i=0;i<=hi;i++){
    slider.value=i;slider.input();
    assert(Math.abs(parseFloat(nodes.lp.textContent)+parseFloat(nodes.qp.textContent)-100)<.02);
    assert(Number.isFinite(+nodes.epoch.textContent));
 }
 console.log(lang,hi+1,'native steps and all buttons passed');
}
