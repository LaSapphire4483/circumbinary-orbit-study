const fs=require('fs'),vm=require('vm'),assert=require('assert');
for (const lang of ['zh','en']) {
 const html=fs.readFileSync('review.'+lang+'.html','utf8'), nodes={};
 for(const [id,v] of [['#state','3'],['#resolution','128000'],['#window','late'],['#metrics',''],['#delta','']]) nodes[id]={value:v,addEventListener:(_,handler)=>nodes[id].update=handler};
 const root={hidden:true,querySelector:id=>nodes[id]};
 vm.runInNewContext(html.split('<script>')[1].split('</script>')[0],{document:{getElementById:()=>root}});
 let count=0;
 for(const j of [0,1,2,3])for(const n of [96000,128000])for(const w of ['late','1740','1730','full']){
   nodes['#state'].value=j;nodes['#resolution'].value=n;nodes['#window'].value=w; nodes['#window'].update();
   const s=nodes['#metrics'].innerHTML;assert(!root.hidden && !/NaN|undefined|null/.test(s));assert.equal((s.match(/<tr/g)||[]).length,6);
   if(w==='late'||w==='1740')assert.equal((s.match(/class="above"/g)||[]).length,j>=2?4:0);
   count++;
 }
 console.log(lang,count,'valid views');
}
