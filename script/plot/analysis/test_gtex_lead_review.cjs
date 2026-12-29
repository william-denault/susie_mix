// Exercise the offline controls and compare every selection against the paired rows.
const fs=require("node:fs"),assert=require("node:assert/strict"),path=require("node:path");
const root=path.resolve(__dirname,"../../../html_reports/gtex/lead_dnase");
const [html,js]=fs.readFileSync(path.join(root,"index.html"),"utf8").split("<script>");
const dom=Object.fromEntries([...html.matchAll(/id="([^"]+)"/g)].map(x=>[x[1],{value:""}]));
for(const [,ref] of html.matchAll(/href="([^"]+)"/g))
 assert(ref.startsWith("#")?dom[ref.slice(1)]:fs.existsSync(path.join(root,ref)),ref);
for(const [k,v] of Object.entries({method:"npmle",scope:"primary",stratum:"all",change:"all"}))dom[k].value=v;
const ui=new Function("document",js.split("</script>")[0]+"\nreturn {get,draw,table,data,rows:()=>filtered};")({getElementById:k=>dom[k]});
assert.equal(ui.data.changed.length,1740);
assert.match(dom.cards.innerHTML,/23.7% → 25.0%/);
for(const m of ["npmle","unimodal"]) for(const s of ["primary","no_segdup"]) for(const q of ["all","lfsr05","lfsr01","lfsr10","remainder"]){
  dom.method.value=m;dom.scope.value=s;dom.stratum.value=q;
  ui.draw();
  const r=ui.get(q);
  assert.equal(ui.rows().length,+r.pairs);
  for(const kind of ["gained","lost","neither","both"]){
    dom.change.value=kind;
    assert.equal(ui.table(),+r[kind]);
  }
  assert.equal(ui.rows().filter(p=>p.additive_dist&&p.slider_dist&&+p.slider_dist<+p.additive_dist).length,+r.closer_n);
  assert(!/NaN|undefined/.test(dom.forest.innerHTML+dom.cards.innerHTML+dom.moves.innerHTML));
  dom.clear.onclick();
}
dom.method.value="npmle";dom.scope.value="primary";dom.stratum.value="all";ui.draw();
dom.next.onclick();assert.match(dom.count.textContent,/13–24/);
dom.query.value="C2orf74 muscle";dom.query.oninput();
assert.equal(ui.table(),1);assert.match(dom.pairs.innerHTML,/10,134 → 95/);
dom.query.value="CYP4F11 thyroid";assert.equal(ui.table(),2);
console.log("All 20 selections, peak transitions, TSS counts, paging and gene searches verified.");
