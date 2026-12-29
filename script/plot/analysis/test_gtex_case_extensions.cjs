// Exercise the same offline JS as the published case explorer.
const fs = require('node:fs');
const path = require('node:path');
const assert = require('node:assert/strict');
const base = path.resolve(__dirname, '../../../html_reports/cases');
const [head, raw] = fs.readFileSync(path.join(base, 'extensions.html'), 'utf8').split('<script>');
const dom = {};
for (const [, id] of head.matchAll(/\bid="([^"]+)"/g)) {
  dom[id] = {value: '', setAttribute(k,v) { this[k] = v; }};
}
for (const [, id, v] of head.matchAll(/<select id="(\w+)"><option value="(\w+)"/g)) dom[id].value = v;
const ui = new Function('document',raw.split('</script>')[0]+'\nreturn {pages,rows,show,go}')({
  getElementById: id => dom[id]
});
function file(href) {
  const name = href.split('#')[0];
  assert.ok(name && fs.existsSync(path.resolve(base, name)), href);
}
for (const [, href] of head.matchAll(/href="([^"#]+)"/g)) file(href);
for (const r of ui.rows) file(r.href);
assert.equal(ui.pages.length,22);
ui.pages.forEach((title,i) => {
  dom['p'+i].onclick();
  assert.equal(dom.picture.alt,title);
  assert.equal(dom.full.href,'case_extensions.pdf#page='+(i+1));
  file(dom.picture.src);
  file(dom.full.href);
});
assert.equal(dom.next.disabled,true);
dom.back.onclick();
assert.equal(dom.next.disabled,false);
function change(id,v,count) {
  dom[id].value = v;
  dom[id].oninput();
  assert.equal(ui.show(),count,id+'='+v+' '+dom.count.textContent);
}
assert.equal(ui.show(),202);
change('signal','yes',22);
change('signal','large',13);
change('kind','one',8);
change('signal','any',311);
change('signal','yes',67);
change('signal','large',8);
change('min2','5',3);
for (const gene of ['TSKS','RNF182','SULT1C2']) assert.ok(dom.list.innerHTML.includes(gene));
change('gap','10000',1);
assert.ok(dom.list.innerHTML.includes('RNF182'));
dom.reset.onclick();
assert.equal(ui.show(),2279);
for (const r of ui.rows) {
  for (const field of [r.bf,r.leadbf]) assert.equal(field.split('<br>').length,r.b);
  if(r.evidence==='saved') {
    assert.doesNotMatch(r.bf+r.leadbf,/†|—|NaN/);
  } else {
    assert.doesNotMatch(r.leadbf,/\d/);
    if(r.evidence==='reconstructed') assert.match(r.bf,/†/);
    else assert.doesNotMatch(r.bf,/\d/);
  }
}
const merged=head.includes('validated_lbf_66173564_01');
change('evidence','saved',merged?369:362);
change('evidence','reconstructed',merged?210:211);
change('evidence','none',merged?1700:1706);
dom.reset.onclick();
dom.nextrows.onclick();
assert.match(dom.count.textContent,/^51–100 /);
dom.prevrows.onclick();
assert.match(dom.count.textContent,/^1–50 /);
change('query','cks1b',ui.rows.filter(r=>/cks1b/i.test(r.name)).length);
dom.kind.value = 'zero';
change('signal','negative',1);
assert.ok(dom.list.innerHTML.includes('Liver'));
assert.match(dom.list.innerHTML,/2\.56.*9\.74/);
change('query','absent gene',0);
dom.reset.onclick();
change('query','tsks',ui.rows.filter(r=>/tsks/i.test(r.name)).length);
assert.match(dom.list.innerHTML,/88\.71.*8\.26.*96\.17.*15\.73/);
console.log('Checked all 22 pages, 2279 source links, CS counts, LBFs, delta, genotype and gap filters.');
