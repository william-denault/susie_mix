// Run offline after publishing the matrix and both source galleries.
const assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path');
const base=path.resolve(__dirname,'../../../html_reports/cases');
const [header,js]=fs.readFileSync(path.join(base,'matrix.html'),'utf8').split('<script>');
function check(ref){
  assert.ok(fs.existsSync(path.resolve(base,ref.split('#')[0])),ref);
}
for(const [,href] of header.matchAll(/(?:src|href)="([^"]+)"/g))check(href);
const dom={};
function create(markup){
  for (const [,id] of markup.matchAll(/\bid="([^"]+)"/g)){
    dom[id]={value:'',setAttribute(k,v){this[k]=v;},set innerHTML(s){this.html=s;if(id==='pick'||id==='grid')create(s)},get innerHTML(){return this.html}};
  }
}
create(header);
for (const [,id,val] of header.matchAll(/<select id="(\w+)"[^>]*><option value="(\w+)"/g))dom[id].value=val;
const ui=new Function('document',js.split('</script>')[0]+'\nreturn {rows, cells, featured, showRow, get list(){return filtered}};')({
  getElementById(id){assert.ok(dom[id],id);return dom[id]}
});
assert.equal(ui.rows.length,23936);
assert.equal(ui.cells.length,48);
for(const r of ui.rows){assert(!/undefined|NaN/.test(ui.showRow(r)));if(r.url)check(r.url);}
for(const metric of ['total','large','calls','multiple','untied','newlead','screened','job']){
  dom.metric.value=metric;dom.metric.onchange();
  const counts=ui.cells.map(()=>0);
  for (const r of ui.list)counts[r.b*6+r.a]++;
  ui.cells.forEach((c,i)=>assert.equal(counts[i],i===0?0:c[metric],metric+' '+i));
}
for(const [i,f] of ui.featured.entries()){
  dom['ex'+i].onclick();assert.ok(dom.title.textContent.startsWith(f[0]));check(dom.hero.src);check(dom.detail.href);
}
dom.reset.onclick();dom.cell0.onclick();assert.equal(ui.list.length,0);
dom.cell7.onclick();assert.equal(ui.list.length,19707);
dom.metric.value='large';dom.metric.onchange();assert.equal(ui.list.length,223);
dom.direction.value='equal';dom.direction.onchange();assert.equal(ui.list.length,108);
dom.reset.onclick();dom.cell12.onclick();assert.equal(ui.list.length,139);
dom.find.value='TEKT3';dom.find.oninput();assert.equal(ui.list.length,1);
assert.ok(dom.body.innerHTML.includes('#2166AC')&&dom.body.innerHTML.includes('#923797'));
dom.reset.onclick();dom.cell13.onclick();assert.equal(ui.list.length,311);
dom.find.value='tsks';dom.find.oninput();assert.equal(ui.list.length,1);
assert.ok(dom.body.innerHTML.includes('#C33F28')&&dom.body.innerHTML.includes('#183247'));
dom.reset.onclick();dom.plots.value='yes';dom.plots.onchange();assert.equal(ui.list.length,3450);
dom.next.onclick();assert.match(dom.page.textContent,/^41/);
dom.prev.onclick();assert.match(dom.page.textContent,/^1–40/);
console.log('All rows, cell counts, filters, colours, pagination, 3,450 original plots and nine featured figures passed.');
