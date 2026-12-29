"""Build the offline GTEx case heatmap and five illustrated examples."""
from collections import defaultdict
import csv, hashlib, io, json, re, shutil, sys
from pathlib import Path
from tempfile import TemporaryDirectory
from pypdf import PdfReader, PdfWriter
from reportlab.pdfgen.canvas import Canvas
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'functions'))
from gtex_case_graphics import W,H,fonts,rect,text,SUB,CS_PALETTE,NEG,POS,UNCALLED

WEB=Path('html_reports/cases')
P=Path('plot/analysis')
FIRST=P/'gtex_cases_visual_66173564_03'
EXT=P/'gtex_case_extensions_66173564_03'
SCAN=Path('slider_fit_npmle_unimod/summaries/npmle/vs_susie1.0/plot')
MEM=Path('enrichment/comparison/mix18_followup/e1997c7d83caa2c6e82a0fcef191cbf6/20261225T224609_2437963/tables/cs/cs_membership.csv')
sources=set()
SCRIPT=Path('script/plot/analysis/gtex_case_matrix.py')
PAGES=[('CKS1B',1,3),('ZNF205',0,2),('TSKS',0,3),('MDGA1',0,9),('TEKT3',1,16)]
def read(p):
    sources.add(p)
    with p.open(encoding='utf-8-sig',newline='') as f:yield from csv.DictReader(f)
def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def key(r):return r['gene'],r['tissue']
def book(dst, suffix=None):
    fonts()
    first=P/("gtex_cases_visual_"+suffix) if suffix else FIRST
    ext=P/("gtex_case_extensions_"+suffix) if suffix else EXT
    books=[first/'visual_cases.pdf',ext/'case_extensions.pdf']
    sources.update(books)
    readers=list(map(PdfReader,books))
    w=PdfWriter()
    w.add_metadata({'/Title':'GTEx | Five examples of non-additive fine-mapping'})
    for i,(gene,file,number) in enumerate(PAGES):
        ref=readers[file].pages[number-1]
        h=float(ref.mediabox.height)
        assert gene in ref.extract_text() and ref.mediabox.width==W and h>=H
        # Keep all vector marks. Only replace the running page folio.
        layer=io.BytesIO()
        c=Canvas(layer,pagesize=(W,h),invariant=True)
        rect(c,757,h-39,90,22,'#ffffff')
        text(c,W-30,h-32,f"{i+1:02d}   /   {len(PAGES):02d}",11,SUB,True,"right")
        c.showPage()
        c.save()
        page=w.add_page(ref)
        page.merge_page(PdfReader(layer).pages[0])
        w.add_outline_item(gene,i)
    w.write(dst)
    out=PdfReader(dst)
    assert len(out.pages)==len(out.outline)==5
    for i,(gene,_,_) in enumerate(PAGES):
        assert gene in out.pages[i].extract_text()

def assemble(src):
    matrix=[{k:int(v) for k,v in x.items()} for x in read(src/'matrix.csv')]
    sources.add(src/'inputs.csv')
    evidence={}
    for r in read(SCAN/'multi_tissue_slider/high_purity_members.csv'):
        if r['lead']=='TRUE' and r['status']=='ok':
            evidence[key(r),r['cs']]=(r['snp'],r['delta_mean'],r['lfsr'],r['pip'],r['n2'])
    # Prefer the archived component-specific lead record when it is available.
    for r in read(SCAN/'slider_case_credible_sets.csv'):
        if float(r['purity'])>.5:
            evidence[key(r),r['cs']]=tuple(r['lead_'+s] for s in ['snp','delta_mean','lfsr','pip','n2'])
    by_region=defaultdict(list)
    for r in read(MEM):
        if r['method']!='npmle':continue
        name=r['cs']
        info=evidence.get((key(r),name))
        v=[name,int(r['lead_snp'].split('_')[1]),float(r['cs_lfsr']),int(r['n_dup']),int(r['n_snps'])]
        if info:
            snp,delta,lfsr,pip,n2=info
            assert snp.startswith(r['lead_snp']+'_') and 0<=float(lfsr)<=1
            v.extend([float(delta),float(lfsr),float(pip),int(n2)])
        by_region[key(r)].append(v)
    items=[]
    for x in read(src/'cases.csv'):
        sets=sorted(by_region[key(x)],key=lambda z:int(z[0][1:]))
        assert len(sets)==int(x['b'])
        assert any(v[2]<.05 for v in sets)==bool(int(x['calls']))
        assert any(v[2]<.05 and abs(v[5])>.42 for v in sets)==bool(int(x['large']))
        if x['pdf']:assert Path(x['pdf']).is_file()
        items.append([*key(x),*[int(x[k]) for k in ('a','b','n')],round(float(x['D']),4),
                      *[int(x[k] or 0) for k in ('screened','job','untied_bp','changed_bp')],
                      '../../'+x['pdf']+'#page='+x['page'] if x['pdf'] else '',sets])
    assert len(items)==23936 and len(matrix)==48
    print('SNP-level data for',sum(len(z)>5 for item in items for z in item[-1]),'of 25875 sets')
    return [matrix,items,CS_PALETTE,NEG,POS,UNCALLED]

def build(label,visual,suffix=None):
    assert __debug__ and all(re.fullmatch('[a-z0-9_]+',x) for x in (label,visual))
    assert suffix is None or re.fullmatch('66173564_[0-9]+',suffix)
    src=Path('summary/analysis')/label
    target=P/visual
    if target.exists():raise FileExistsError(target)
    with TemporaryDirectory(dir=P) as tmp:
        stage=Path(tmp)/visual
        stage.mkdir()
        book(stage/'five_cases.pdf',suffix)
        data=assemble(src)
        template=SCRIPT.with_suffix('.html')
        sources.update([SCRIPT,template,Path('script/plot/functions/gtex_case_graphics.py')])
        html=template.read_text(encoding='utf8').replace('__SOURCE__',label)
        (stage/'matrix.html').write_text(html.replace('__DATA__',json.dumps(data,separators=(',',':')).replace('<',r'\u003c')),encoding='utf8')
        with (stage/'manifest.csv').open('w',newline='') as f:
            w=csv.writer(f)
            w.writerow(['path','sha256'])
            for p in sorted(sources):w.writerow([p.as_posix(),digest(p)])
            for name in ['matrix.html','five_cases.pdf']:w.writerow([(target/name).as_posix(),digest(stage/name)])
        stage.rename(target)
    for name in ['matrix.html','five_cases.pdf']:shutil.copyfile(target/name,WEB/name)
    print('Published',target)
if __name__=='__main__':build(*sys.argv[1:])
