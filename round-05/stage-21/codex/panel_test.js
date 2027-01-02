const fs=require('fs'),vm=require('vm'),assert=require('assert');
for(const lang of ['zh','en']){
 const html=fs.readFileSync('report.'+lang+'.html','utf8');
 const elems={};
 for(const [id,x] of [['state','j3_ref'],['steps',128000],['window','late'],['ratio',100],['body',''],['reset',''],['weight','']]) elems['#'+id]={value:x,addEventListener:(ev,fn)=>elems['#'+id].update=fn};
 const root={hidden:true,querySelector:x=>elems[x]};
 const script=html.split('<script>')[1].split('</script>')[0];
 vm.runInNewContext(script,{document:{getElementById:()=>root}});
 const ids=[...html.matchAll(/option value="(j[0-3]_[^"]+)"/g)].map(x=>x[1]);assert.equal(ids.length,16);
 let total=0;
 for(const id of ids)for(const n of [96000,128000])for(const w of ['late','1740','1730','full'])for(const a of [5,100,250]){
   for(const [k,v] of [['state',id],['steps',n],['window',w],['ratio',a]])elems['#'+k].value=v;
   elems['#ratio'].update();
   const s=elems['#body'].innerHTML;
   assert(!root.hidden&&!/NaN|undefined|Infinity/.test(s));
   if(a===100)for(const pair of s.matchAll(/<td>([0-9.]+%)<\/td><td class="[^"]+">([0-9.]+%)<\/td>/g))assert.equal(pair[1],pair[2]);
   total++;
 }
 elems['#reset'].update();assert.equal(elems['#ratio'].value,100);console.log(lang,total,'views passed');
}
