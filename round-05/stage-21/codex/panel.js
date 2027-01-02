'use strict';
function panel(records, node, zh) {
  const msg = (cn,en) => zh ? cn : en;
  const find = id => node.querySelector('#'+id);
  const fmt=(x,n)=>Number(x).toFixed(n);
  function show() {
    const id=find('state').value,window=find('window').value,n=Number(find('steps').value);
    const matching=records.filter(r => r.id === id && r.n === n && r.window === window);
    const rows = matching.map(r => {
      const weight=Number(find('ratio').value)/100;
      const a=r.alpha*weight;
      const q=Math.log(r.R)+0.5*Math.log1p(-a*a)-Math.log(a);
      const t=Math.tanh(q/2);
      const resid=Math.sqrt(t*t+(1-t*t)*r.s*r.s);
      const pct=x=>fmt(x*100,4)+'%';
      const labels=[fmt(Number(r.arm.slice(1))/32*100,3)+'%',pct(r.rho),pct(resid),fmt(r.ratio,5),pct(r.s)];
      return '<tr>'+labels.map((v,i)=>'<td'+(i===2?' class="'+(resid<=.02?'near':'far')+'"':'')+'>'+v+'</td>').join('')+'</tr>';
    });
    find('weight').textContent=fmt(Number(find('ratio').value)/100,2)+' × α';
    find('body').innerHTML=rows.length?rows.join(''):'<tr><td colspan="5">'+msg('此窗口无有效配对','No qualifying pair')+'</td></tr>';
  }
  for(const x of ['state','window','steps','ratio'])find(x).addEventListener('input',show);
  find('reset').addEventListener('click',()=>{find('ratio').value='100';show()});
  show(); node.hidden=false;
}
