// Offline smoke test for both prior tables and all 10 new panels.
const fs=require('node:fs'),path=require('node:path'),assert=require('node:assert/strict');
const base=path.resolve(__dirname,'../../../html_reports/cases');
const [html,script]=fs.readFileSync(path.join(base,'gains.html'),'utf8').split('<script>');
const dom={};
function element(){
  return {value:'',setAttribute(k,v){this[k]=v},appendChild(b){dom[b.id]=b},
    classList:{active:false,toggle(){return this.active=!this.active}}};
}
function check(href){if(!href.startsWith('#'))assert.ok(fs.existsSync(path.resolve(base,href.split('#')[0])),href)}
for(const [,p] of html.matchAll(/(?:src|href)="([^"]+)"/g))check(p);
for(const [,id] of html.matchAll(/\bid="([^"]+)"/g))dom[id]=element();
for(const [,id,v] of html.matchAll(/<select id="(\w+)"><option value="(\w+)"/g))dom[id].value=v;
const ui=new Function('document','location',script.split('</script>')[0]+'\nreturn {data,show};')({
  createElement:element,getElementById(id){assert.ok(dom[id],id);return dom[id]}
},{hash:''});
assert.equal(dom.sheet.src,'gain-02.png');
assert.equal(ui.data.pages.length,10);
assert.equal(ui.data.rows.length,97);
assert.equal(typeof ui.data.extra,'boolean');
const counts=ui.data.extra?[0,8,5,3,3,5,5,5,5,0]:[0,0,0,0,3,0,0,0,0,0];
assert.deepEqual(ui.data.evidence.map(rows=>rows.length),counts);
for(let n=0;n<10;n++){
  dom['case'+n].onclick();
  assert.equal(dom['case'+n]['aria-pressed'],'true');
  assert.equal(dom.pdf.href,'gain_examples.pdf#page='+(n+1));
  check(dom.sheet.src);
  assert.equal(dom.evidence.hidden,n===0||n===9);
  assert.equal(dom.bfTable.hidden,counts[n]===0);
  assert.equal((dom.bfRows.innerHTML.match(/<tr>/g)||[]).length,counts[n]);
  assert.doesNotMatch(dom.bfRows.innerHTML,/undefined|NaN/);
  for (const row of ui.data.evidence[n]){
    assert.ok(row.lead_lbf && row.component_lbf);
    assert.ok(dom.bfRows.innerHTML.includes('<td>'+Number(row.component_lbf).toFixed(2)+'</td><td>'+Number(row.lead_lbf).toFixed(2)+'</td>'));
  }
  if(n===1)assert.match(dom.annotation.textContent,/positive δ in all nine tissues/);
  if(n===5){
    assert.match(dom.annotation.textContent,/Only NPMLE L1/);
    assert.match(dom.annotation.textContent,/27-SNP additive set/);
    if(ui.data.extra){
      assert.match(dom.bfRows.innerHTML,/SuSiE 1.0.*23.78/);
      assert.deepEqual(ui.data.evidence[n].map(r=>r.model),['additive','npmle','npmle','unimodal','unimodal']);
    }
    else assert.match(dom.bfNote.textContent,/no saved log Bayes factors/);
  }
}
dom.prev.onclick();assert.equal(dom.sheet.src,'gain-09.png');
dom.next.onclick();assert.equal(dom.next.disabled,true);
dom.zoom.onclick();assert.equal(dom.zoom['aria-pressed'],'true');
for(const [m,counts] of [['npmle',[47,22,14,25]],['unimodal',[50,23,14,27]]]){
  dom.prior.value=m;
  ['all','yes','single','none'].forEach((v,i)=>{
    dom.other.value=v;dom.other.onchange();
    const links=[...dom.body.innerHTML.matchAll(/href="([^"]+)"/g)];
    assert.equal(links.length,counts[i]);
    for(const [,p] of links)check(p);
    assert.doesNotMatch(dom.body.innerHTML,/undefined|NaN/);
  });
  dom.other.value='single';dom.find.value='NMRK1';dom.find.oninput();
  assert.match(dom.body.innerHTML,/75,069,774/);
  assert.match(dom.body.innerHTML,/Ovary, Thyroid/);
  dom.clear.onclick();
}
console.log('Verified gallery navigation, saved log BF tables, both priors, cross-tissue filters and all 97 plot links.');
