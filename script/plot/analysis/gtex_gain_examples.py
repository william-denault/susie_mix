"""Render the incremental GTEx cases and publish an offline gallery with cross-tissue links."""
import csv, hashlib, json, re, shutil, subprocess, sys
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
from pypdf import PdfReader
from reportlab.pdfgen.canvas import Canvas
from gtex_case_pdfs import check_page
from gtex_case_inputs import EVIDENCE, EXTRA, FOCAL, SAVED, fit_scores, AUDITS
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'functions'))
sys.path.insert(0, str(Path("script/analysis/case_studies").resolve()))
import kank3_review as kank3
from gtex_case_graphics import W,H,fonts,NEG,POS,UNCALLED
from gtex_extension_graphics import marks,case_page,attach_lbf,component_bf,lead_bf
from gtex_gain_graphics import overview,recurrence
from gtex_model_table import annotate, SOURCES as TABLE_INPUTS

SCRIPT=Path('script/plot/analysis/gtex_gain_examples.py')
SOURCES={SCRIPT,SCRIPT.with_suffix('.html'),SCRIPT.with_name('gtex_case_pdfs.py'),
         SCRIPT.with_name('gtex_case_inputs.py'),FOCAL/'inputs.csv',SAVED/'COMPLETE',EVIDENCE.parent/'inputs.csv'}
SOURCES.update(SCRIPT.parents[1]/'functions'/('gtex_'+f+'_graphics.py') for f in ['case','extension','gain'])
WEB=Path('html_reports/cases')
CASES={
 ('L1TD1','Blood Vessel'):("An extra set","The departure recurs at the shared singleton",
    "Both Slider priors estimate positive δ at the L1 singleton in nine tissues. Four meet CS lfsr < 0.05 under both priors.",
    "Slider retains both SuSiE sets and adds L3, 75,620 bp from L1. L3 shares no variant with either SuSiE set.",
    "Only five donors carry two copies at the L3 lead. Its CS lfsr of 0.517 gives little evidence for a departure from additivity."),
 ('L1TD1','Salivary Gland'):("Lead replacement","The two Slider sets both change the shortlist",
    "Neither four-SNP set contains the original SuSiE singleton. Within each Slider set several variants tie for the highest PIP.",
    "At L1 the CS lfsr is 0.256. At L2 only two donors have two copies of the lead allele and δ is fixed throughout the set.",
    "The four L2 SNPs recur together in lung under both Slider priors. The two tissues may share donors."),
 ('L1TD1','Lung'):("Purity threshold","A smaller set passes the purity threshold with δ fixed at zero",
    "Four of the twelve SuSiE candidates form the Slider set. Minimum |r| increases from 0.097 to 0.979.",
    "The same four SNPs form the second set in salivary gland. Only one lung donor carries two copies of the lead allele.",
    "Because δ is fixed for all four SNPs, this set cannot provide evidence about the sign or size of non-additivity."),
 ('LGALS7','Salivary Gland'):("Duplication sensitivity","A large departure in a duplicated region",
    "Slider retains 16 of 54 SuSiE candidates. The heterozygote mean is close to the two-copy mean and the lead δ is +0.914.",
    "Seven of the 16 variants, including the lead, overlap segmental duplications. The largest Slider PIP is only 0.087.",
    "The genotype pattern is striking. Mapping ambiguity and limited SNP resolution make this a sensitivity example."),
 ('KANK3','Testis'):("Unpaired example","Both Slider priors recover the same two sets",
    "Only NPMLE L1 meets CS lfsr < 0.05 (0.043). Its lead is tied, and eight donors carry two copies of the displayed allele.",
    "A historical 27-SNP additive set contains all 25 L1 SNPs and none of the five L2 SNPs.",
    "Donor and SNP identities could not be verified across runs. We exclude KANK3 from paired comparisons."),
 ('NMRK1','Nerve'):("Two singletons","Two well-supported associations with little evidence for non-additivity",
    "The original two-SNP set narrows to L1. L2 lies outside the original set. Both leads have at least 60 two-copy donors.",
    "Both Slider priors resolve the same two singletons. Neither NPMLE δ passes even the 0.10 threshold.",
    "Both methods also report the L2 SNP as a singleton in thyroid and ovary."),
 ('PIGZ','Skin'):("Nearby leads","Two distinct single-SNP sets only 37 bp apart",
    "The peaks nearly coincide at this scale. Their coordinates and PIPs distinguish the shared lead from the second association.",
    "SuSiE also reports the second SNP as a singleton in blood vessel, lung and nerve. Both skin CS lfsrs exceed 0.4.",
    "All three genotype groups are well represented. Local LD and haplotype structure warrant checking before inferring two mechanisms."),
 ('GSTM3','Nerve'):("Overlapping sets","One original set contributes candidates to both Slider sets",
    "SuSiE places two candidates in one set. Slider retains one as a singleton and places the other in a second, two-SNP set.",
    "Both Slider sets intersect the original set. Only one can be matched under one-to-one pairing.",
    "Component log BFs describe conditional association. Neither Slider set has a significant departure at CS lfsr < 0.05.")
}

if EXTRA:
    CASES[kank3.PAIR]=("Matched additive refit","A second association emerges before purity filtering",
        "L1 retains 25 of 27 additive candidates. All five L2 SNPs lie outside that set. Their additive PIPs are below 0.0001.",
        "Both Slider priors assign the L2 lead a PIP of 0.408. Its set shows little evidence of non-additivity (CS lfsr 0.321 and 0.414).",
        "L1 passes the 0.05 threshold only under NPMLE (0.043 versus 0.076). Eight donors carry two copies at the displayed lead.")
    CASES['L1TD1','Blood Vessel']=(*CASES['L1TD1','Blood Vessel'][:4],
        "L3 has modest conditional support (component LBF 2.39). Only five donors carry two copies at its lead. CS lfsr is 0.517.")
    CASES['L1TD1','Salivary Gland']=(*CASES['L1TD1','Salivary Gland'][:3],
        "L2 has a component LBF of 44.46. Only two donors have two copies of the lead allele, and δ is fixed throughout L2.",
        "The same four SNPs form a set in lung and breast under both Slider priors. These tissues can share donors.")
    CASES['L1TD1','Lung']=(*CASES['L1TD1','Lung'][:3],
        "The component LBF changes little, from 5.02 to 5.56. Only one lung donor carries two copies of the Slider lead allele.",
        "Slider fixes δ at zero for all four SNPs. The change in purity provides no direct evidence of non-additivity.")

def read(p):
    SOURCES.add(p)
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))

def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def key(r):return r['gene'],r['tissue']

def case_evidence(comp):
    """Check both focal captions and collect native BFs for the illustrated cases."""
    saved=read(EVIDENCE)
    assert len(comp)==36 and attach_lbf(comp,saved)==(36 if EXTRA else 3)
    kank=[z for z in read(FOCAL/'components.csv') if key(z)==('KANK3','Testis')]
    assert len(kank)==4 and attach_lbf(kank,saved)==(4 if EXTRA else 0)
    old={(z['model'],z['cs']):z for z in read(FOCAL/'historical.csv') if key(z)==('KANK3','Testis')}
    by_set={(z['model'],z['cs']):z for z in kank}
    assert set(old)==set(by_set)=={(m,c) for m in ('npmle','unimodal') for c in ('L1','L2')}
    for (m,c),z in by_set.items():
        h=old[m,c]
        members=set(z['members'].split(';'))
        assert members==set(by_set['npmle',c]['members'].split(';'))
        assert h['paired']=='FALSE' and h['historical_additive_size']=='27'
        assert len(members)==int(h['slider_size'])==(25 if c=='L1' else 5)
        assert len(members.intersection(h['historical_additive_members'].split(';')))==int(h['overlap'])==(25 if c=='L1' else 0)
        assert z['n_positive']==('1' if m=='npmle' else '0')
        if c=='L1':
            assert z['lead_tied']=='TRUE' and z['lead_n2']=='8'
    assert round(float(by_set['npmle','L1']['cs_lfsr']),3)==.043 and float(by_set['npmle','L2']['cs_lfsr'])>.05
    shared=read(FOCAL/'l1td1_shared.csv')
    primary,=[z for z in comp if key(z)==('L1TD1','Blood Vessel') and z['model']=='npmle' and z['cs']=='L1']
    assert all(z['lead_snp']==primary['lead_snp'] and z['n_snps']=='1' and float(z['lead_delta_mean'])>0 for z in shared)
    assert len(shared)==18 and len({z['tissue'] for z in shared})==9
    for model in ('npmle','unimodal'):
        rows=[z for z in shared if z['model']==model]
        assert len({z['tissue'] for z in rows})==9
        assert {z['tissue'] for z in rows if float(z['cs_lfsr'])<.05}=={'Adipose Tissue','Blood Vessel','Breast','Skin'}
    extra,=[z for z in comp if key(z)==('L1TD1','Blood Vessel') and z['model']=='npmle' and z['cs']=='L3']
    assert extra['lead_n2']=='5' and round(float(extra['cs_lfsr']),3)==.517
    assert abs(int(extra['lead_position'])-int(primary['lead_position']))==75620 and not extra['overlap_hp'] and not extra['overlap_low']
    # The illustrated PDF tracks only SuSiE 1.0 and Slider NPMLE. Include
    # the unimodal sensitivity fit for KANK3 in the gallery alongside them.
    records=comp+[z for z in kank if z['model']=='unimodal']
    fields=('model','cs','lead_snp','component_lbf','lead_lbf')
    data=[]
    for k in CASES:
        rows=[z for z in records if key(z)==k and z.get('lbf_status')=='ok']
        rows.sort(key=lambda z:(z['model'],z['cs']))
        data.append([{f:z[f] for f in fields} for z in rows])
    assert sum(map(len,data))==(38 if EXTRA else 3)
    return [[],*data,[]]

def cohorts(src,cross,stage):
    gains=read(src/'gain_regions.csv')
    disjoint=read(cross/'disjoint_leads.csv')
    nmrk=read(cross/'nmrk1.csv')
    agg={}
    rows=[]
    for m in ['npmle','unimodal']:
        dist=[r for r in disjoint if r['method']==m]
        n=Counter(map(key,dist))
        selected=[r for r in gains if r['method']==m and float(r['threshold'])==.05 and
                  r['called_sets']=='neither' and r['forced_mass']=='none']
        overlaps=sum(r['susie_hp']=='0' and r['slider_hp']=='1' and n[key(r)]==0 for r in selected)
        unique={key(r) for r in selected if r['susie_hp']=='1' and r['slider_hp']=='2' and n[key(r)]==1}
        hits=[r for r in dist if key(r) in unique]
        agg[m]=(len(selected),overlaps,len(hits),sum(bool(r['other_tissues']) for r in hits),
                sum(bool(r['other_singletons']) for r in hits))
        assert agg[m]=={'npmle':(1072,901,47,22,14),'unimodal':(1087,907,50,23,14)}[m]
        idx=Path('slider_fit_npmle_unimod/summaries')/m/'vs_susie1.0/plot'
        pages={key(r):r for r in read(idx/'slider_page_index.csv') if key(r) in unique and r['status']=='ok' and r['folder']=='slider_more_cs/1_vs_2'}
        for r in hits:
            q=pages.get(key(r))
            if q:
                path=idx/q['pdf']
                assert path.is_file()
                r['source']=path.as_posix()+'#page='+q['page']
            else:r['source']=''
        rows.extend(hits)
    with (stage/'one_to_two.csv').open('w',encoding='utf8',newline='') as h:
        w=csv.DictWriter(h,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return agg,nmrk,sorted(rows,key=lambda r:(not r['other_singletons'],not r['other_tissues'],r['gene'],r['tissue']))

def render(src,cross,stage):
    fonts()
    agg,nmrk,browse=cohorts(src,cross,stage)
    counts={(r['method'],float(r['threshold']),r['group']):int(r['regions']) for r in read(src/'census.csv')}
    assert counts['npmle',.05,'no_call']==2059 and counts['npmle',.05,'matched_only']==90
    priors={r['tissue']:r['npmle_pct'] for r in read(Path('output/figure_manuscript/priors/prior_ranked.csv'))}
    regs=read(src/'regions.csv')
    comp=read(src/'components.csv')
    evidence=case_evidence(comp)
    if EXTRA:
        SOURCES.update(kank3.SOURCES)
        refit=kank3.load(EVIDENCE, FOCAL/'historical.csv')
        region,=[r for r in regs if key(r)==kank3.PAIR]
        assert region['sample_check']=='unavailable' and region['n']=='211'
        region.update(sample_check='ids_match', susie_hp='1', unimodal_hp='2', gap_min_bp='22001',
                      **{m+'_D':z['likelihood_difference'] for m,z in refit.scores.items()})
        comp=[z for z in comp if key(z)!=kank3.PAIR]
        for z in refit.components:
            if z['model']!='unimodal':
                comp.append(dict(z,retained='True',matched='TRUE' if z['overlap_hp'] else 'FALSE',
                                 add_cs=z['overlap_hp'],gap_bp=z['nearest_additive_lead_bp']))
        fields=('model','cs','lead_snp','component_lbf','lead_lbf')
        evidence[1+list(CASES).index(kank3.PAIR)]=[
            {f:z[f] for f in fields} for z in sorted(refit.sets,key=lambda z:(z['model'],z['cs']))]
        assert sum(map(len,evidence))==39
    SOURCES.update(TABLE_INPUTS)
    annotate(comp)
    assert list(map(key,regs))==list(CASES)
    pdf=stage/'gain_examples.pdf'
    cv=Canvas(str(pdf),pagesize=(W,H),invariant=True,pageCompression=1)
    cv.total=len(regs)+2
    cv.setTitle('GTEx | More high-purity credible sets and the evidence for non-additivity')
    cv.setAuthor('GTEx case review')
    overview(cv,counts)
    cv.showPage()
    pages=[['Scan overview','Both Slider priors','When Slider reports more credible sets']]
    for i,r in enumerate(regs,2):
        k=key(r)
        zs=[z for z in comp if key(z)==k]
        sl=[z for z in zs if z['model']=='npmle' and z['retained']=='True']
        orig=Path(r['original'])
        SOURCES.add(orig)
        page=PdfReader(orig).pages[int(r['page'])-1]
        check_page(page,dict(**r,method='npmle',donors=r['n']),sl)
        # The archived KANK3 page supplies only the existing conditional-expression panels.
        # Draw both PIP tracks from the numerical matched export on the same SNP grid.
        if EXTRA and k==kank3.PAIR:
            _,boxes,stack=marks(page,sl,baseline=False)
            centre={-1:NEG,0:UNCALLED,1:POS}
            tracks=[[(int(p['position'])/1e6, float(p['pip']),
                      (p['cs'],centre[int(p['delta_sign_lfsr_05'])]) if p['cs'] else None)
                     for p in refit.tracks[m].values()] for m in ('additive','npmle')]
            art=tracks,boxes,stack
        else:
            art=marks(page,sl,baseline=r['sample_check']!='unavailable')
        case_page(cv,i,(*k,*CASES[k]),r,zs,art,priors[k[1]],r['tss'])
        cv.showPage()
        pages.append([k[0]+' / '+k[1],CASES[k][0],CASES[k][1]])
    SOURCES.update([*AUDITS.values(),SAVED/"regions.csv"])
    recurrence(cv,agg,nmrk,fit_scores({("NMRK1",t) for t in ("Nerve","Thyroid","Ovary")}))
    cv.showPage()
    cv.save()
    pages.append(['Across tissues','NMRK1 and the scan','Does the extra lead recur in other tissues?'])
    doc=PdfReader(pdf)
    assert len(doc.pages)==len(doc.outline)==len(pages)==10
    for i,r in enumerate(regs,1):
        text=doc.pages[i].extract_text()
        if EXTRA and key(r)==kank3.PAIR:
            assert all(x in text for x in ("+25.98","+26.06","22,001","23.78","45.57","5.09"))
            assert 'unavailable' not in text
        assert r['gene'] in text and all(z['lead_snp'] in text for z in comp
                if key(z)==key(r) and z['model']=='npmle' and z['retained']=='True')
        for z in comp:
            if key(z)==key(r) and (z['model']=='additive' or z['model']=='npmle' and z['retained']=='True'):
                assert component_bf(z) in text and lead_bf(z) in text
    subprocess.run(['pdftoppm','-scale-to','1700','-png',str(pdf),str(stage/'gain')],check=True)
    assert all((stage/f'gain-{p:02d}.png').stat().st_size>30000 for p in range(1,11))
    data=json.dumps(dict(pages=pages,rows=browse,evidence=evidence,extra=EXTRA),separators=(',',':')).replace('<',r'\u003c')
    template=SCRIPT.with_suffix('.html').read_text(encoding='utf8')
    (stage/'gains.html').write_text(template.replace('__DATA__',data),encoding='utf8')

def build(label,cross,visual):
    assert __debug__ and all(re.fullmatch('[a-z0-9_]+',x) for x in (label,cross,visual))
    src=Path('summary/analysis')/label
    rec=src.parent/cross
    target=Path('plot/analysis')/visual
    if target.exists():raise FileExistsError(target)
    SOURCES.update([src/'inputs.csv',rec/'inputs.csv',src/'case_lbf_plus.zip'])
    with TemporaryDirectory(dir=target.parent) as tmp:
        stage=Path(tmp)/visual
        stage.mkdir()
        render(src,rec,stage)
        products=sorted(stage.iterdir())
        with (stage/'manifest.csv').open('w',newline='') as f:
            w=csv.writer(f)
            w.writerow(['path','sha256'])
            for p in sorted(SOURCES):w.writerow([p.as_posix(),digest(p)])
            for p in products:w.writerow([(target/p.name).as_posix(),digest(p)])
        stage.rename(target)
    for p in products:shutil.copyfile(target/p.name,WEB/p.name)
    shutil.copyfile(src/'case_lbf_plus.zip','case_lbf_plus.zip')
    print('Published',target,'and',WEB/'gains.html')

if __name__=='__main__':build(*sys.argv[1:])
