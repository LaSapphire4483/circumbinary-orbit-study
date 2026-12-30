const fs=require('fs'),assert=require('assert'),vm=require('vm')
for(const language of ['zh','en']){
 const markup=fs.readFileSync('review.'+language+'.html','utf8');
 const code=markup.match(/<script>([\s\S]*?)<\/script>/)[1],ids={};
 for(const x of markup.matchAll(/ id="([^"]+)"/g))ids[x[1]]={style:{},selectedIndex:2};
 vm.runInNewContext(code,{document:{getElementById:id=>ids[id]}})
 assert.equal(ids.sandbox.hidden,false)
 for(let j=0;j<4;j++){
    ids.pick.selectedIndex=j; ids.pick.onchange()
    const x=[ids.m0.textContent,ids.m1.textContent].map(parseFloat);
    assert(x[0]>=98 && ((j<2)==(x[1]>=98)))
    ids.weight.value=''+(+ids.weight.min+10)
    ids.weight.oninput()
    ids.oy.onclick();assert(parseFloat(ids.m0.textContent)>99.9)
    ids.oo.onclick();assert(parseFloat(ids.m1.textContent)>99)
    ids.reset.onclick();assert.equal(parseFloat(ids.m1.textContent),x[1])
    console.log(language,j,x)
 }
}
