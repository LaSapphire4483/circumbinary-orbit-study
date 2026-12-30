'use strict';
function showGrid(rows, root, zh) {
  const word = (a,b) => zh ? a : b;
  const field = id => root.querySelector('#'+id);
  function draw() {
    const center = +field('state').value;
    const n = +field('resolution').value;
    const w = field('window').value;
    const out = [];
    const deltas = [];
    for (const [k,label] of [['L0','0%'],['L05','50%'],['L1','100%']]) {
      const pair = ['C','N'].map(team => rows.find(r => r.team===team && r.center===center && r.window===w && r.model===k && r.n===n));
      deltas.push(Math.abs(pair[0].rho - pair[1].rho));
      for (const row of pair) {
        const pct = x => (x*100).toFixed(5)+'%';
        const keys = [label,row.team==='C'?'Codex':'Neon',row.A.toFixed(4),row.B.toFixed(4),row.G.toFixed(6),pct(row.rho),pct(row.floor),row.offset.toFixed(5)+'°'];
        const flagged = row.rho > 0.02;
        out.push('<tr class="'+(flagged?'above':'below')+'">'+keys.map((x,i) => '<td'+(i===5?' class="mark"':'')+'>'+x+'</td>').join('')+'</tr>');
      }
    }
    field('metrics').innerHTML=out.join('');
    field('delta').textContent = word('三档中，双方残余比例的最大绝对差为 ','The largest absolute difference in residual fraction over the three settings is ')+Math.max(...deltas).toExponential(2)+word('。下界假定方向完全相反。',' as a fraction. The lower bound assumes exact opposition.');
  }
  for(const id of ['window','state','resolution']) field(id).addEventListener('change',draw);
  draw();
  root.hidden=false;
}
