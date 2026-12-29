// Node smoke test against the generated, offline report. No browser dependencies.
const fs=require('node:fs'), assert=require('node:assert/strict'), path=require('node:path');
const base=path.resolve(__dirname,'../../../html_reports/cases');
const page=fs.readFileSync(path.join(base,'index.html'),'utf8');
const [markup,script]=page.split('<script>');
const ids=new Set(Array.from(markup.matchAll(/\bid="([^"]+)"/g),m=>m[1]));
for(const m of markup.matchAll(/\b(?:href|src)="([^"]+)"/g)){
  const [file,anchor]=m[1].split('#');
  if(file)assert(fs.existsSync(path.resolve(base,file)),file);
  else assert(ids.has(anchor),anchor);
}
const dom={};
for(const id of ids){
  dom[id]={value:'',checked:false,innerHTML:'',setAttribute(k,v){this[k]=v},addEventListener(name,fn){this[name]=fn},querySelector(){return {}}};
}
for(const [,id,value] of markup.matchAll(/<select id="(\w+)"><option value="(\w+)"/g)) dom[id].value=value;
for(const group of ['regions','pairs'])for(const key of ['next','prev'])dom[group+key]={};
const doc={getElementById:k=>{assert(dom[k],k);return dom[k]}};
const ui=new Function('document',script.split('</script>')[0]+'\nreturn {data, pair, region, showRegions, showPairs};')(doc);
const nResults=id=>Number(dom[id].innerHTML.match(/of ([\d,]+) results/)?.[1].replaceAll(',','')||0);
const change=(id,v)=>{dom[id].value=v;dom[id].input()};
assert(markup.includes('selected_cases.pdf')&&markup.includes('shared_snp_profiles.csv'));
const profileRows=markup.split('<tbody id="profileRows">')[1].split('</tbody>')[0];
assert.equal((profileRows.match(/<tr>/g)||[]).length,7);
for(const [gene,n,a,b,shared] of [
  ['ERAP2',25,16,15,15],['RGS11',4,2,1,1],['SPTBN5',17,3,2,2],['MIF',18,7,9,7],
  ['NPIPB2',27,21,21,21],['MDGA1',18,5,5,5],['CLHC1',15,3,2,2]
]){
  const line=profileRows.split('</tr>').find(s=>s.includes('>'+gene+'</a>'));
  assert(line && line.includes([n,a,b,shared].map(x=>'<td>'+x+'</td>').join('')),gene);
}
assert.equal([...ids].filter(id=>/^choose[0-9]+$/.test(id)).length,19);
for(let j=1;j<=19;j++){
  dom['choose'+j].onclick();
  assert.equal(dom['view'+j].hidden,false);
  assert.equal(dom['choose'+j]['aria-pressed'],'true');
  assert.equal(dom.whichCase.textContent,'Page '+j+' of 19');
  assert.equal(dom.guide.disabled,j===19);
}
dom.backCase.onclick();assert(!dom.view18.hidden);
dom.nextCase.onclick();assert(!dom.view19.hidden);
dom.choose1.onclick();
assert.equal(nResults('regions'),38);
assert.equal(nResults('pairs'),3935);
dom.regionsnext.onclick();
assert(dom.regions.innerHTML.includes('11–20'));
dom.regionsprev.onclick();
change('find','mdga1');
assert(dom.regions.innerHTML.includes('Esophagus'));
change('find','');
change('kind','shift');change('find','CEP192');
assert(dom.regions.innerHTML.includes('107,204'));
change('find','');change('kind','extra');
assert.equal(nResults('regions'),67);
change('distance','10000');assert.equal(nResults('regions'),3);
dom.untied.checked=true;dom.untied.input();assert.equal(nResults('regions'),1);
assert(dom.regions.innerHTML.includes('APIP')&&dom.regions.innerHTML.includes('43,968')&&dom.regions.innerHTML.includes('85,697'));
dom.untied.checked=false;dom.untied.input();
change('kind','shift');assert.equal(nResults('regions'),36);
change('distance','0');change('kind','extra');change('find','MYLK4');
assert(dom.regions.innerHTML.includes('112,591')&&dom.regions.innerHTML.includes('0 bp from'));
change('find','TSKS');
assert.equal(nResults('regions'),1);
assert(dom.regions.innerHTML.includes('319') && dom.regions.innerHTML.includes('0.454'));
change('find','EFHB');
assert(dom.regions.innerHTML.includes('Fixed 0'));
change('find','');change('kind','multiple');
change('model','unimodal');assert.equal(nResults('regions'),29);
change('query','no match at all');assert.equal(nResults('pairs'),0);
dom.erap.onclick();assert.equal(nResults('pairs'),1);assert(dom.pairs.innerHTML.includes('chr5_96916728_G_A_b38_G'));
change('query','');
for(const m of ['npmle','unimodal']){
  change('model',m);change('prior',m);change('kind','all');
  for(const s of ui.data[m].stats.filter(s=>s[1]===.05)){
    change('scope',s[0]);assert.equal(nResults('pairs'),s[3]);
    dom.low.checked=true;dom.low.input();
    assert(nResults('pairs')>0);dom.low.checked=false;dom.low.input();
  }
  for(const d of ui.data[m].pairs)assert(!ui.pair(d).includes('undefined'));
  for(const d of ui.data[m].cases)assert(!ui.region(d).includes('undefined'));
  console.log(m,ui.data[m].cases.length,'region rows and',ui.data[m].pairs.length,'recurrence rows passed.');
}
assert(dom.largeRows.innerHTML.includes('STAP2'));
assert.equal((dom.largeRows.innerHTML.match(/<tr /g)||[]).length,12);
dom.findlarge.onclick();assert.equal(nResults('regions'),205);
dom.prefer.checked=true;dom.prefer.input();assert.equal(nResults('regions'),8);
change('sizeCS','0.6');assert.equal(nResults('regions'),5);
change('prior','npmle');change('scope','lead_pip50');change('repeat','2');
change('sizeSNP','0.5');assert.equal(nResults('pairs'),4);
change('sizeSNP','0.8');assert.equal(nResults('pairs'),1);
dom.erap.onclick();assert.equal(nResults('pairs'),1);assert(dom.pairs.innerHTML.includes('ERAP2'));
console.log('Navigation, static links, magnitude filters and rendering passed.');
