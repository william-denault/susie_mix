"""Build the GTEx case extension from the reviewed analysis and the R plots."""
import csv,sys,shutil,subprocess,re,json,hashlib,zipfile,math
from pathlib import Path
from collections import defaultdict
from tempfile import TemporaryDirectory
from html import escape
from reportlab.pdfgen import canvas
from pypdf import PdfReader
from gtex_case_pdfs import check_page
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"functions"))
from gtex_case_graphics import W,H,fonts
from gtex_model_table import annotate, SOURCES as TABLE_INPUTS
from gtex_extension_graphics import (marks,case_page,tsks,intro,dec,attach_lbf,
                                     component_bf,lead_bf)

P=Path('slider_fit_npmle_unimod/summaries/npmle/vs_susie1.0')
from gtex_case_inputs import SAVED, EXTRA, N_PAIRS, N_COMPONENTS, N_REGIONS, N_SAVED, N_RECON
WEB=Path('html_reports/cases')
PDF='case_extensions.pdf'
inputs={Path("script/plot/analysis/gtex_case_inputs.py")}
def read(p):
    inputs.add(p)
    with p.open(encoding='utf-8-sig',newline='') as f:yield from csv.DictReader(f)
def key(z):return z['gene'],z['tissue']
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def save(p,rows):
    with p.open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

CASES=[
 ('CKS1B','Liver','New set','Twelve two-copy donors and one candidate SNP',
  'SuSiE reports no set at any purity. The two-copy mean rises sharply while the first two groups have similar means.',
  'The unimodal fit selects the same SNP (δ −0.770, CS lfsr 0.0087). No donor had a zero count.',
  'SNP-collapsed MIX gives PIP 0.989 and 99.3% recessive coding weight at this SNP. This weight is separate from the δ lfsr.'),
 ('SLC37A3','Colon','New set','The original colon example has a smaller two-copy group',
  'Only six donors carry two copies. The set contains 14 SNPs and just exceeds the purity threshold.',
  'The component LBF is 2.42 and the lead LBF is 9.44. Both quantify association conditional on other fitted effects.',
  'The unimodal fit reports no set even though its D is positive. A favourable D alone does not guarantee a retained set.'),
 ('CLDN1','Small Intestine','New set','Thirteen two-copy donors and a clear recessive pattern',
  'There is no SuSiE set at any purity. Both Slider priors report a 13-SNP set with a large negative δ.',
  'The lead is tied and has low marginal PIP. This is an example of the genotype pattern with uncertain SNP identity.',
  'The mean is nearly unchanged with one copy and decreases sharply with two. No donor had a zero count.'),
 ('FAM83D','Colon','Purity change','The lead is unchanged as the set shrinks from 111 to 26 SNPs',
  'Both models prioritize the same SNP (0 bp gap). SuSiE reports a set with purity 0.466 that falls below the filter.',
  'Slider retains a subset with purity 0.923. The unimodal analysis also reports a high-purity set with this lead.',
  'Nine donors carry two copies. The low lead PIP leaves substantial uncertainty about the causal SNP.'),
 ('TPSD1','Small Intestine','Reprioritization','A 1,992 bp shift from four candidate SNPs to one',
  'The original SuSiE lead is absent from the Slider set. The selected SNP overlaps a pooled DNase peak.',
  'Its PIP rises from 0.242 to 0.971. The unimodal fit selects the same SNP with δ +0.503.',
  'SNP-collapsed MIX also favors this SNP (PIP 0.998). The models use the same donors.'),
 ('MDGA1','Small Intestine','Shared SNP','The same lead as in adrenal gland, with stronger localization',
  'Both methods select the same lead (0 bp gap). The two-SNP SuSiE set becomes a singleton with Slider.',
  'Twenty-two donors carry two copies. The unimodal fit has δ +0.431 and the same singleton.',
  'The lead at chr6:37,695,848 also has positive δ calls in adrenal gland, thyroid, esophagus and blood.'),
 ('MDGA1','Adrenal Gland','Shared SNP','A consistent direction despite greater uncertainty about SNP identity',
  'Both methods prioritize chr6:37,695,848 (0 bp gap) and retain the same four SNPs. There are 27 two-copy donors.',
  'Slider raises the lead PIP from 0.377 to 0.457. Both priors meet CS lfsr < 0.05.',
  'The posterior mean is below the 0.42 screen. This tissue is shown to compare the same SNP across tissues.'),
 ('SULT1C2','Breast','Additional set','Two near-certain singleton sets separated by 690 bp',
  'Both priors select the same two SNPs in breast, nerve and adipose tissue. SuSiE has only the first in each tissue.',
  'The second SNP is just 65 bp from the TSS. In all three tissues the first set meets CS lfsr < 0.05 and the second does not.',
  'Eight breast donors carry two copies at L1. Zero counts in 5.6% of donors and ties limit the visual interpretation.'),
 ('RNF182','Blood','Additional set','The leads are 37,847 bp apart but both already led SuSiE sets',
  'Only the first SuSiE set passes the purity filter. Slider also retains the second, with the same recorded lead.',
  'The first Slider lead is tied. Its departure is large, although the SNP is poorly resolved and the other set has 53 SNPs.',
  'There are zero counts in 6.9% of donors and visible ties. This is a sensitivity example.'),
 ('ADAD2','Adipose Tissue','Additional set','The two leads are 9,841 bp apart',
  'Both recorded leads are unchanged. The second set falls from seven SNPs to five and now passes the purity threshold.',
  'The first effect is slightly below the magnitude screen. Its two-copy group includes 17 donors.',
  'Zero counts affect 2.3% of donors. The second lead has a small δ estimate.'),
 ('CYP4F11','Thyroid','Additional set','The strong non-additive lead and the extra lead are 17,892 bp apart',
  'The lead at chr19:15,934,939 has 92 two-copy donors. The additional L3 at 15,917,047 shares no SNP with either SuSiE set.',
  'The same pair leads sets in adrenal gland. One member of the other thyroid set (L1) overlaps a segmental duplication.',
  'L2 and L3 are outside the duplication mask. Six thyroid donors had zero counts.'),
 ('CYP4F11','Adrenal Gland','Additional set','The same pair of SNPs as in thyroid',
  'The first lead is unchanged. L2 has no overlap with the only SuSiE set and is 17,892 bp from the first lead.',
  'The L1 departure is smaller than 0.42. At L2, only four donors carry two copies and much of the δ mass is at zero.',
  'The two tissue fits can share donors. Both Slider sets are outside the duplication mask.'),
 ('CYP4F11','Small Intestine','Purity change','Twenty two-copy donors at the same recessive-like lead as in thyroid',
  'The lead remains 72 bp from the TSS. The SuSiE set has purity just below 0.50 and shrinks from 27 SNPs to six.',
  'A single donor has zero expression. The set has no member in the segmental duplication mask.',
  'The heterozygote mean is closer to the zero-copy group than to the two-copy group.'),
 ('TEKT3','Prostate','Two extra sets','A large negative δ at the second lead, 170,142 bp from the first',
  'Both Slider sets overlap a single 965-SNP low-purity SuSiE set. At L2, 29 donors carry two copies.',
  'Both priors support a large negative δ at this site. The L2 set has no member in a segmental duplication.',
  'Thirteen of the 15 L1 SNPs overlap duplications. Treat the regional comparison with caution.'),
 ('GRIN3B','Nerve','Two extra sets','A comparison with two high-PIP leads and no clear δ departure',
  'SuSiE reports a 10-SNP set with purity 0.272. The first Slider singleton belongs to that set. The second does not.',
  'Both priors return the same two singleton sets, 6,376 bp apart. Neither set meets the CS lfsr threshold.',
  'The difference could reflect how the models fit multiple signals. A targeted refit would help separate possible explanations.'),
 ('TCERG1L','Thyroid','Two extra sets','Two Slider sets overlap one low-purity SuSiE set',
  'Both high-purity SuSiE leads stay fixed. Slider L2 and L4 overlap SuSiE L2 and their leads are only 97 bp apart.',
  'The called departure at L1 is modest. The two additional sets have δ estimates close to zero.',
  'The extra sets cannot establish two independent causal variants at this distance. Only six donors carry two copies at L2.'),
 ('TUBB2A','Blood','Same singleton','The same SNP with a different interpretation of one allele copy',
  'Both fits isolate the same singleton with PIP above 0.999. The SNP lies in a pooled DNase peak.',
  'At δ +0.457, the fitted heterozygote reaches 73% of the homozygote contrast. The unimodal estimate is +0.470.',
  'All three genotype groups are well represented. This is a change in the fitted expression pattern at a fixed SNP.'),
 ('KIAA0930','Muscle','Same singleton','A large departure at a well-localized muscle eQTL',
  'The same SNP leads a singleton under both models. The two Slider estimates agree (NPMLE +0.509 and unimodal +0.511).',
  'The fitted one-copy effect reaches about three quarters of the homozygote contrast. The three groups include 477 donors.',
  'The lead overlaps a pooled DNase peak. No donor had a zero count.'),
 ('ZGRF1','Ovary','Same lead','One set in both fits, with nine of the original 30 candidates retained',
  'The same SNP leads both sets. Its PIP rises from 0.433 to 0.899 even as estimated purity falls from 0.654 to 0.600.',
  'The two-copy group has 27 donors. The large negative estimates agree in direction across priors (−0.839 and −0.708).',
  'Both CS lfsrs are close to 0.05. The sample is small and this example was selected for its genotype pattern.'),
 ('HLA-DOB','Nerve','Three sets in both models','The L2 lead changes by 4,466 bp while the other two stay fixed',
  'At L2, the set shrinks from seven SNPs to five. Slider estimates δ −0.426 with 58 two-copy donors.',
  'Both priors also retain L1 and L3. At L1 the CS lfsr is below 0.05 only under NPMLE.',
  'The L3 two-copy group has one donor. Its δ is fixed at zero. The genotype interpretation here concerns L2.'),
]

def prepare(src):
    regs={key(r):r for r in read(src/'regions.csv')}
    comp=defaultdict(list)
    for r in read(src/'components.csv'):comp[key(r)].append(r)
    aux={key(r):r for r in read(src/'targets.csv')}
    if EXTRA:
        aux.update({key(r):r for r in read(Path("summary/analysis/gtex_gain_examples_65958480_01/targets.csv"))})
    inputs.add(SAVED/'COMPLETE')
    saved=list(read(SAVED/'sets.csv'))
    assert len(aux)==N_PAIRS and aux=={key(r):r for r in read(SAVED/'targets.csv')}
    assert len(saved)==N_COMPONENTS and all(r['lbf_status']=='ok' and r['component_lbf'] and r['lead_lbf'] for r in saved)
    # This table contains selected gain regions. Other exported tissues are in the full lookup.
    assert attach_lbf((z for group in comp.values() for z in group),saved)==(1982 if EXTRA else 1943)
    for k,group in comp.items():
        assert all(('lbf_status' in z)==(k in aux) for z in group)
    assert all(k[:2] not in aux for k in CASES[16:])
    assert all(k[:2] in aux for k in CASES[:16])
    links={(r['gene'],r['tissue'],r['cs']):r for r in read(Path("summary/analysis/gtex_leads_65958480_01/lead_distances.csv")) if r['method']=='npmle'}
    tss={key(r):r['tss'] for r in links.values()}
    forced={(*key(z),z['cs']):z['cs_forced_mass'] for z in read(P/'plot/slider_case_credible_sets.csv')}
    for k,cs in comp.items():
        if k not in {c[:2] for c in CASES}:continue
        for z in cs:
            if z['model']=='npmle' and z['retained']=='True':
                partner=links.get((*k,z['cs']),{})
                z.update(matched=partner.get('matched','FALSE'),add_cs=partner.get('add_cs',''),
                         cs_forced_mass=forced[(*k,z['cs'])])
                if z['matched']=='TRUE':
                    assert z['add_cs'] in z['overlap_hp'].split(',')
                else:
                    assert not z['overlap_hp'] or partner
    prior={r['tissue']:r['npmle_pct'] for r in read(Path("output/figure_manuscript/priors/prior_ranked.csv"))}
    maps={}
    for r in read(P/'plot/slider_page_index.csv'):
        if r['status']=='ok' and (r['folder']=='slider_cs_lfsr_lt_0.05' or r['gene']=='GRIN3B' and r['tissue']=='Nerve'):
            maps[key(r)]=r
    for k in [('SULT1C2',t) for t in ['Breast','Nerve','Adipose Tissue']]:
        for m in ['npmle','unimodal']:
            assert {z['lead_position'] for z in comp[k] if z['model']==m and z['n_snps']=='1'}=={'108287884','108288574'}
        assert regs[k]['susie_all']=='1'
    return regs,comp,tss,prior,maps

def report(src,stage,label):
    fonts()
    regs,comp,tss,prior,maps=prepare(src)
    inputs.update(TABLE_INPUTS)
    annotate(z for c in CASES for z in comp[c[:2]] if z["model"] in ("additive","npmle"))
    rows=[]
    summary=[]
    out=stage/PDF
    cv=canvas.Canvas(str(out),pagesize=(W,H),invariant=True,pageCompression=1)
    cv.total=len(CASES)+2
    cv.setTitle("GTEx | Additional signals, recessive effects and shared SNPs")
    cv.setSubject(label)
    intro(cv,1,regs,comp)
    cv.showPage()
    hp=[z for (g,t),v in comp.items() if g=='TSKS' for z in v if z['model']=='npmle' and z['retained']=='True']
    assert len(hp)==12 and len(set(z["tissue"] for z in hp))==10
    assert all(z['lbf_status']=='ok' for z in hp)
    assert sum(float(z['lead_lfsr'])<.05 for z in hp)==1
    tsks(cv,2,regs,comp,hp)
    cv.showPage()
    for i,c in enumerate(CASES,3):
        k=c[:2]
        r=regs[k]
        rows=[z for z in comp[k] if z['model']=='npmle' and z['retained']=='True']
        desc=maps[k]
        p=P/'plot'/desc['pdf']
        inputs.add(p)
        print(i,*k,flush=True)
        with p.open('rb') as file:
            page=PdfReader(file).pages[int(desc['page'])-1]
            check_page(page,dict(**desc,method='npmle',donors=r['n']),rows)
            art=marks(page,rows)
        case_page(cv,i,c,r,comp[k],art,prior[k[1]],tss.get(k,''))
        summary.append(dict(page=i,gene=k[0],tissue=k[1],original=p.as_posix(),source_page=desc['page'],
                            max_dots_at_printed_height=art[2],headline=c[3]))
        cv.showPage()
    cv.save()
    doc=PdfReader(out)
    assert len(doc.pages)==len(doc.outline)==cv.total
    assert all(doc.get_destination_page_number(b)==i for i,b in enumerate(doc.outline))
    skin=doc.pages[1].extract_text()
    assert all(component_bf(z) in skin and lead_bf(z) in skin for z in hp)
    for row in summary:
        text=doc.pages[int(row['page'])-1].extract_text()
        k=key(row)
        assert row['gene'] in text and dec(regs[k]['npmle_D'],2) in text.replace('−','-')
        assert all(z['lead_snp'] in text for z in comp[k] if z['model']=='npmle' and z['retained']=='True')
        assert 'Component LBF' in ' '.join(text.split()) and 'Lead LBF' in text and 'DNase' in text and '2ΔELL' in text
        for z in comp[k]:
            if z['model']=='additive' or z['model']=='npmle' and z['retained']=='True':
                assert component_bf(z) in text and lead_bf(z) in text
    save(stage/'pages.csv',summary)
    subprocess.run(['pdftoppm','-scale-to','1870','-png',str(out),str(stage/'extend')],check=True)
    return regs,comp,summary


def web(stage,regs,comp,summary,label):
    path=Path('script/plot/analysis/gtex_case_extensions.html')
    inputs.add(path)
    html=path.read_text(encoding='utf8')
    titles=['Counts and evidence','TSKS across tissues']+[v['gene']+' · '+v['tissue'] for v in summary]
    groups={0:'Overview',2:'Recessive patterns',6:'Lead selection and sharing',9:'Separated leads',15:'Multiple additional sets',18:'Equal CS counts'}
    nav=''
    for i,title in enumerate(titles):
        if i in groups:nav+='<small>'+groups[i]+'</small>'
        nav+=f'<button id="p{i}">{i+1:02d}  {escape(title)}</button>'
    pages={key(r):r for r in read(P/'plot/slider_page_index.csv') if r['folder'].startswith('slider_more_cs/') and r['status']=='ok'}
    records=[]
    for k,r in regs.items():
        if int(r['net_gain'])<=0:continue
        q=pages[k]
        p=P/'plot'/q['pdf']
        assert p.is_file() and int(q['page'])>0
        h=sorted((z for z in comp[k] if z['model']=='npmle' and z['retained']=='True'),key=lambda z:int(z['component']))
        calls=[float(z['lead_delta_mean']) for z in h if float(z['cs_lfsr'])<.05]
        def col(f):
            return '<br>'.join(('<strong>'+f(z)+'</strong>') if float(z['cs_lfsr'])<.05 else f(z) for z in h)
        def delta(z):
            from gtex_case_graphics import snp_colour,CS_PALETTE
            hue=CS_PALETTE[h.index(z)]
            code=f'<span style="color:{hue}">{z["cs"]}</span>'
            value='Fixed' if z['lead_delta_forced']=='TRUE' else dec(z['lead_delta_mean'])
            return f'{code} <span style="color:{snp_colour(z)}">{value}</span>'
        records.append(dict(name=escape(' · '.join(k)),href='../../'+p.as_posix()+'#page='+q['page'],
              n=int(r['n']),a=int(r['susie_hp']),b=len(h),gap=int(r['gap_min_bp']) if r['gap_min_bp'] else None,
              min=min(int(z['lead_n2']) for z in h),called=calls,
              ds=col(delta),
              lf=col(lambda z:f"{float(z['cs_lfsr']):.3g}"),bf=col(component_bf),leadbf=col(lead_bf),
              evidence='saved' if all(z.get('lbf_status')=='ok' for z in h) else
                       'reconstructed' if any(z['component_logbf_uniform'] for z in h) else 'none',
              over=r['n_no_overlap'],d=dec(r['npmle_D'],2),u=dec(r['unimodal_D'],2)))
    assert len(records)==2279
    assert [sum(r['evidence']==code for r in records) for code in ('saved','reconstructed','none')]==[N_REGIONS,N_RECON,2279-N_REGIONS-N_RECON]
    assert sum(r['b'] for r in records if r['evidence']=='saved')==N_SAVED
    records.sort(key=lambda z:(not z['called'],-z['min'],-float(z['d'])))
    html=(html.replace('__PAGES__',json.dumps(titles)).replace('__NAV__',nav).replace('__RUN__',label)
          .replace('__SAVED__',SAVED.as_posix())
          .replace('__REGIONS__',str(N_REGIONS)).replace('__SETS__',str(N_SAVED)).replace('__RECON__',str(N_RECON))
          .replace('__DATA__',json.dumps(records,separators=(',',':')).replace('</script','<\\/script')))
    (stage/'extensions.html').write_text(html,encoding='utf8')

def package(src,dest):
    contents={}
    for filename,source in [('run.sh','job/analysis/case_lbf.sh'),('targets.csv',src/'targets.csv'),
                            ('README.md','script/analysis/case_studies/lbf/README.md'),
                            ('export.R','script/analysis/case_studies/lbf/export.R')]:
        path=Path(source)
        inputs.add(path)
        contents['case_lbf/'+filename]=path.read_bytes().replace(b'\r\n',b'\n')
    contents['case_lbf/SHA256SUMS']=''.join(f"{hashlib.sha256(content).hexdigest()}  {name}\n" for name,content in contents.items()).encode()
    with zipfile.ZipFile(dest,'w') as f:
        for name,content in contents.items():
            f.writestr(zipfile.ZipInfo(name),content,compress_type=zipfile.ZIP_DEFLATED)
    with zipfile.ZipFile(dest) as f:
        assert f.testzip() is None and all(f.read(k)==v for k,v in contents.items())

def build(label,visual=None):
    assert __debug__ and re.fullmatch('[a-z0-9_]+',label)
    src=Path('summary/analysis')/label
    visual=visual or label
    assert re.fullmatch('[a-z0-9_]+',visual)
    dest=Path('plot/analysis')/visual
    if dest.exists():raise FileExistsError(dest)
    with TemporaryDirectory(dir=dest.parent) as tmp:
        stage=Path(tmp)/label
        stage.mkdir()
        regs,comp,summary=report(src,stage,visual)
        web(stage,regs,comp,summary,label)
        package(src,stage/'case_lbf.zip')
        inputs.update(map(Path,['script/plot/analysis/gtex_case_extensions.py','script/plot/analysis/gtex_case_pdfs.py','script/analysis_slider_npmle_unimod/case_panels.R',
            'script/plot/functions/gtex_case_graphics.py','script/plot/functions/gtex_extension_graphics.py',src/'inputs.csv',src/'multi_gain.csv']))
        save(stage/'manifest.csv',[dict(path=p.as_posix(),sha256=sha(p)) for p in sorted(inputs)]+
            [dict(path=(dest/p.name).as_posix(),sha256=sha(p)) for p in sorted(stage.iterdir())])
        stage.rename(dest)
    for p in [dest/PDF,*dest.glob('extend-*.png'),dest/'extensions.html']:
        shutil.copyfile(p,WEB/p.name)
    if not Path('case_lbf.zip').exists():shutil.copyfile(dest/'case_lbf.zip','case_lbf.zip')
    print('Published',dest)
if __name__=='__main__':build(*sys.argv[1:])
