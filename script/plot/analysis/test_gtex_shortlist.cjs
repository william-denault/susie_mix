// Smoke-test the published local gallery with a tiny DOM, without a web server.
const fs=require('node:fs'),path=require('node:path'),assert=require('node:assert/strict');
const web=path.resolve(__dirname,'../../../html_reports/cases');
const [markup,code]=fs.readFileSync(path.join(web,'shortlist.html'),'utf8').split('<script>');
function exists(link) {
  const f=link.split('#')[0];
  if(f)assert(fs.existsSync(path.join(web,f)),link)
}
for(const [,href] of markup.matchAll(/href="([^"]+)"/g))exists(href);
assert(markup.includes('href="L1TD1.pdf"')&&markup.includes('href="KANK3_testis.pdf"'));
assert(!/__\w+__/.test(markup));
function element(){return {
   value:'',nodes:[],parentNode:{parentNode:{}},append(x){this.nodes.push(x)},
   setAttribute(a,b){this[a]=b},replaceChildren(){this.nodes=[]},querySelector(){return null}
}}
const dom=Object.fromEntries([...markup.matchAll(/\bid="([^"]+)"/g)].map(x=>[x[1],element()]));
const ui=new Function('document','history','location',code.split('</script>')[0]+'\nreturn {pages,select,table,extra,records};')({
 createElement:element,getElementById:k=>dom[k]
},{replaceState(){}},{hash:'#KANK3'});
assert.equal(dom.title.textContent,'KANK3 / Testis');
assert.equal(dom.note.hidden,false);
if(ui.extra)assert.match(dom.note.textContent,/matched additive refit.*all 25 SNPs.*none of the five.*both Slider priors/);
const total=ui.extra?2013:1951;
assert.equal(dom.paired.nodes.length,15);
assert.equal(dom.focalResults.hidden,!ui.extra);
assert(markup.includes('href="L1TD1.pdf#page=3"'));
if(ui.extra){
 const expected=[
  ['KANK3 · Testis','L1','45.57','45.61'],
  ['KANK3 · Testis','L2','5.09','5.10'],
  ['L1TD1 · Blood Vessel','L3','2.39','2.39'],
  ['L1TD1 · Breast','L2','27.83','27.74'],
  ['L1TD1 · Breast','L3','15.03','14.99']
 ];
 for(const [name,cs,npmle,unimodal] of expected){
  const tr=dom.paired.nodes.find(row=>row.nodes[0].textContent===name && row.nodes[1].textContent===cs);
  assert.equal(tr.nodes[3].textContent,npmle);
  assert.equal(tr.nodes[6].textContent,unimodal);
 }
}
assert.equal(dom.paired.nodes.filter(r=>r.nodes[0].textContent.startsWith('KANK3')).length,2);
assert.equal(dom.paired.nodes.filter(r=>r.nodes[1].textContent.endsWith('*')).length,2);
for(const tr of dom.paired.nodes){
 const cells=tr.nodes.map(td=>td.textContent);
 assert.equal(cells.length,9);
 for(const j of [3,4,6,7]){
  if(ui.extra)assert.match(cells[j],/^-?\d+\.\d{2}$/);
  else assert.equal(cells[j],'—');
 }
 if(ui.extra&&cells[0].startsWith('KANK3'))assert.equal(cells[8],cells[1]==='L1'?'0.0758':'0.4136');
 if(cells[0]==='L1TD1 · Blood Vessel'&&cells[1]==='L3')assert.equal(cells[5],'0.5168');
}
assert.equal(typeof ui.extra,'boolean');
assert.equal(ui.records.length,total);
assert(markup.includes(ui.extra?'431 selected gene–tissue pairs, 416 contributed 2,013':'419 selected gene–tissue pairs, 404 contributed 1,951'));
dom.show.onclick();assert.equal(ui.table(),ui.extra?5:0);
assert.equal(dom.note.textContent.includes('both Slider priors'),ui.extra);
dom.method.value='additive';assert.equal(ui.table(),ui.extra?1:0);
if(ui.extra)assert.equal(dom.cells.nodes[0].nodes[8].textContent,'23.78');
for(const model of ['npmle','unimodal']){
  dom.method.value=model;
  assert.equal(ui.table(),ui.extra?2:0);
  if(ui.extra)assert.deepEqual(dom.cells.nodes.map(row=>row.nodes[3].textContent).sort(),['L1','L2']);
}
for(const [tissue,count] of [['Blood Vessel',8],['Salivary Gland',5],['Lung',3]]){
  ui.select(ui.pages.find(p=>p.gene==='L1TD1'&&p.tissue===tissue));
  assert.equal(dom.note.hidden,ui.extra);
  dom.show.onclick();assert.equal(ui.table(),ui.extra?count:0);
}
for(const row of ui.records){
  assert(row[8]&&Number.isFinite(Number(row[8]))&&row[9]&&Number.isFinite(Number(row[9])));
}
assert.equal(ui.pages.length,46);
for (const p of ui.pages){
  ui.select(p);exists(dom.picture.src);exists(dom.pdf.href);
  assert.equal(dom.full.href,'shortlisted_cases.pdf#page='+p.page);
}
dom.filter.value='MDGA1';dom.filter.oninput();
assert.equal(dom.list.nodes.filter(e=>e.onclick).length,4);
dom.reset.onclick();assert.equal(ui.table(),total);
dom.after.onclick();assert.match(dom.count.textContent,/26–50/);
dom.query.value='TSKS skin';dom.method.value='npmle';
assert.equal(ui.table(),2);
assert.deepEqual(dom.cells.nodes.map(row=>row.nodes[8].textContent).sort(),['8.26','88.71']);
dom.query.value='LGALS7 Salivary';dom.method.value='';assert.equal(ui.table(),3);
console.log('46 cases and links, KANK3 and L1TD1 access,',total,'saved component rows and lookup checks passed.');
