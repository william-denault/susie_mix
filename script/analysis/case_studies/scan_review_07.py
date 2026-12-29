"""Check the eight plotted cases against independent scan summaries and original refits.
Usage from susie_mix: python -B script/analysis/case_studies/scan_review_07.py 07
Run case_review_07.R first. All positions in tables use GRCh38, one-based.
"""
from pathlib import Path
import csv, hashlib, sys, io, gzip, zipfile, math, bisect
from collections import defaultdict, Counter
if not __debug__ or len(sys.argv)!=2 or not sys.argv[1].isdigit(): raise SystemExit("Use Python with assertions and specify a fresh numeric run suffix")
A=Path("summary/analysis"); D=A/"case_inputs_04_66323625"; R=A/"paired_panels_66323625_06"
O=A/("case_review_66323625_"+sys.argv[1]); assert (O/"observed_contrasts.csv").is_file()
B=Path("slider_fit_npmle_unimod/summaries")
ST=A/"cyp_stability_v2_66277124"
F=A/("paired_panels_66323625_"+sys.argv[1])
csv.field_size_limit(12000000)
files=set()
def read(p,small=False):
    files.add(p)
    with p.open(encoding="utf-8-sig",newline="") as f:
        if small:
            head=next(f)
            return list(csv.DictReader([head]+[l for l in f if any(w in l for w in words)]))
        return list(csv.DictReader(f))
def write(p,rows):
    with p.open("x",encoding="utf8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def sha(f):
    with f.open("rb") as fp:return hashlib.file_digest(fp,"sha256").hexdigest()
def gt(r):return r['gene'],r['tissue']
def eq(a,b):return math.isclose(float(a),float(b),abs_tol=1e-9)
def truth(v):return v.lower()=="true"
for line in (D/"SHA256SUMS").read_text().splitlines():
    h,f=line.split();assert sha(D/f)==h;files.add(D/f)
s=read(R/"sets.csv"); genes={r['gene'] for r in s}; pairs={gt(r) for r in s}
words=tuple('"'+g+'"' for g in genes)
mm=[r for r in read(D/"members.csv") if gt(r) in pairs]
api=read(R/"forest.csv")
cs=defaultdict(list)
for r in mm:cs[gt(r)+(r["model"],r["cs"])].append(r)
assert len(cs)==32 and len(mm)==1229
ab=[];summ=[];forest=[];scan=[]
for model in ['npmle','unimodal']:
    root=B/model/"vs_susie1.0"
    regs=[r for r in read(root/"agreement_cs.csv",True) if r["gene"] in genes]
    lead_sum=read(root/"plot/slider_case_credible_sets.csv")
    hp=read(root/"plot/multi_tissue_slider/high_purity_members.csv",True)
    for r in regs:
        if r["model"]=="additive" and model=="unimodal":continue
        method="additive" if r["model"]=="additive" else model
        scan.append(dict(gene=r['gene'],tissue=r['tissue'],model=method,cs=r['cs'],lead=r['lead_snp'],
                         size=r['n_snps'],purity=r['purity'],pip=r['lead_pip'],converged=r['converged']))
        if gt(r) not in pairs:continue
        if method!="unimodal":
            key=gt(r)+(method,r["cs"]);m=cs[key]
            assert set(r["members"].split(";"))=={v["snp"] for v in m}
            assert len(m)==int(r["n_snps"]) and eq(m[0]["purity"],r["purity"])
            lead,=[v for v in m if truth(v["lead"])]
            assert lead["snp"]==r["lead_snp"] and eq(lead["pip"],r["lead_pip"])
            ab.append(key)
        if method!="additive":
            ss,=[v for v in s if gt(v)==gt(r) and v["lead_snp"]==r["lead_snp"]]
            suf="" if model=="npmle" else "_uni"
            assert truth(r['converged'])==truth(ss['converged'+suf])
            for f in ("n_snps","purity","lead_pip"):assert eq(r[f],ss[f+suf]),(gt(r),f)
            v,=[t for t in lead_sum if gt(t)==gt(r) and t['lead_snp']==r['lead_snp']]
            for f in ("lead_n0","lead_n1","lead_n2","cs_lfsr","lead_lfsr","lead_delta_mean"):
                if not v[f] or v[f]=='NA':assert ss[f+suf] in ("","NA")
                else:assert eq(v[f],ss[f+suf]),(gt(v),f)
            assert truth(v['lead_delta_forced'])==truth(ss['lead_delta_forced'+suf])
            ref={x['snp'] for x in cs[gt(r)+('npmle',ss['cs'])]}
            members=set(r['members'].split(';'))
            summ.append(dict(gene=r['gene'],tissue=r['tissue'],model=model,lead=r['lead_snp'],
                n=len(members),shared_with_npmle=len(ref&members),converged=r['converged'],lead_pip=r['lead_pip'],
                delta=v['lead_delta_mean'],snp_lfsr=v['lead_lfsr'],cs_lfsr=v['cs_lfsr']))
    for item in api:
        target={'ITGAD':31393250,'CYP4F11':15934939}[item['gene']]
        q,=[r for r in hp if gt(r)==gt(item) and truth(r['lead']) and int(r['snp'].split('_')[1])==target]
        if model=="npmle":
            for k in ['pip','delta_mean','delta_lo','delta_hi','lfsr','n0','n1','n2']:assert eq(item[k],q[k]),(gt(q),k)
        forest.append(dict(gene=q['gene'],tissue=q['tissue'],model=model,pip=q['pip'],delta=q['delta_mean'],
                           lfsr=q['lfsr'],converged=q['converged'],call=float(q['lfsr'])<.05))
assert len(ab)==32 and len(summ)==38 and len(forest)==48
for method in ['npmle','unimodal']:
    f=[r for r in forest if r['gene']=="CYP4F11" and r['model']==method]
    assert all(float(r["delta"])<0 for r in f)
    print(method,len(f),sum(r["call"] for r in f),sum(truth(r["converged"]) for r in f),sum(truth(r["converged"]) and r["call"] for r in f))
# Match within each tissue, rechecking BED half-open intervals with no lead-only shortcuts.
positions=defaultdict(list)
for x in mm:positions[x["snp"].split("_")[0]].append(int(x["bp"]))
positions={k:sorted(set(v)) for k,v in positions.items()}
def bed_hits(lines):
    hits=set()
    for l in lines:
        a=l.rstrip().split(b'\t',3);c=a[0].decode()
        if c not in positions:continue
        v=positions[c];i=bisect.bisect_right(v,int(a[1]))
        while i<len(v) and v[i]<=int(a[2]):
            hits.add((c,v[i]));i+=1
    return hits
mask=Path("output/slider_followup_inputs/ucsc_hg38")
def hitfile(name):
    p=mask/name;files.add(p)
    with p.open("rb") as f:return bed_hits(f)
peaks=hitfile("wgEncodeRegDnaseClustered.bed");dup=hitfile("genomicSuperDups.bed")
tissue={};files.add(Path("tissue_dnase.zip"))
with zipfile.ZipFile("tissue_dnase.zip") as zipf:
    for r in csv.DictReader(io.StringIO(zipf.read("tissue_dnase/tracks/manifest.csv").decode("utf-8-sig"))):
        if r['tissue'] not in {x[1] for x in pairs} or r['status']!='ok':continue
        raw=zipf.read("tissue_dnase/tracks/"+r['path'])
        assert hashlib.sha256(raw).hexdigest()==r['sha256']
        with gzip.GzipFile(fileobj=io.BytesIO(raw)) as f:tissue[r["tissue"]]=bed_hits(f)
def point(r):return r['snp'].split('_')[0],int(r["bp"])
anns=[]; flags=[]
for (g,t,model,k),members in cs.items():
    lead,=[q for q in members if truth(q['lead'])]
    rec=dict(gene=g,tissue=t,model=model,cs=k,lead=lead["bp"],n=len(members))
    for title,h in [('pooled',peaks),('matched',tissue.get(t)),('dup',dup)]:
        rec[title+'_lead']=point(lead) in h if h is not None else "unavailable"
        rec[title+'_count']=sum(point(x) in h for x in members) if h is not None else "unavailable"
    anns.append(rec)
    if g=='TPSD1' and model=='additive':
        for x in members:flags.append(dict(bp=x['bp'],dnase=point(x) in peaks,dup=point(x) in dup))
assert len(flags)==4
for r in read(R/'leads.csv'):
    if r['model']=='unimodal':continue
    a,=[q for q in anns if gt(q)==gt(r) and q["model"]==r["model"] and q['lead']==r['bp']]
    assert a['pooled_lead']==truth(r['pooled_dnase'])
    if r['matched_dnase']:assert a['matched_lead']==truth(r['matched_dnase'])
# Recompute sharing probabilities on the prior grid from normalized H0-H4 weights.
comp=read(A/"itg_review_65958480_01/components.csv")
coloc=read(R/"coloc.csv")
for r in coloc:
    c,=[x for x in comp if x['tissue']=='Liver' and x['method']==r['method'] and x['signal']=='1']
    assert c['n_common']=='1200' and float(c['top_pp'])>.9999 and c['top_snp']=='chr16_31393250_T_C_b38'
    rest=sum(float(c['H'+str(i)]) for i in range(4))
    for j in range(5,10):
        p=float(c['H4'])*10**(5-j)
        assert eq(p/(rest+p),r['H4_p12_1e'+str(j)])
    assert any(y['tissue']=='Liver' and y['method']==r['method'] and y['signal']=='2' and y['status']=='low_gwas_mass' for y in comp)
compared=read(ST/"paired.csv")
assert len(compared)==46 and sum(truth(c['converged_replay']) for c in compared)==12
assert all(truth(c['converged_extended']) and c['n_cs_extended']==c['n_cs_replay'] for c in compared)
fit=read(ST/'fits.csv'); ext=[x for x in fit if x['stage']=='extended' and x['model']!='susie_1_0']
assert len(ext)==46 and all(truth(x['converged']) for x in ext)
# Check all retained sets and lead IDs in the sufficiency test for both priors.
c=read(ST/"components.csv")
for g,t in [('TSKS','Skin'),('CYP4F11','Thyroid'),('CYP4F11','Adrenal Gland')]:
    for prior in ('npmle','unimodal'):
        def membership(model):
            return {(q['lead'],frozenset(q['members'].split(';'))) for q in c if gt(q)==(g,t) and
                    q['prior']==prior and q['stage']=='extended' and q['model']==model and truth(q['hp'])}
        assert membership("full") and membership("full")==membership("primary_only")
refits=[]
for r in ext:
    if r['model'] not in ['full','all_fixed','primary_fixed','primary_only','secondary_fixed','secondary_only']:continue
    refits.append(dict(gene=r['gene'],tissue=r['tissue'],n=r['n'],prior=r['prior'],fit=r['model'],
        iterations=r['iterations'],total=r['n_cs'],p_pip=r['primary_pip'],s_pip=r['secondary_pip'],s_size=r['s_cs_size']))
for orig in read(R/'refits.csv'):
    new,=[v for v in refits if gt(v)==gt(orig) and v["fit"]==orig["fit"] and v['prior']==orig['prior']]
    for k in ('iterations','total','p_pip','s_pip'):assert eq(new[k],orig[k]),k
assert len(refits)==36
# SNP-first, 18th EM update. Do not use coding-first MIX.
mix=Path("summary/susie_mix/iteration_018_snp/e1997c7d83caa2c6e82a0fcef191cbf6/tables/snps.csv")
files.add(mix)
with mix.open(encoding="utf8") as f:
    head=next(f)
    results=list(csv.DictReader([head]+[l for l in f if l.split(',')[0].strip('"') in genes]))
chosen={gt(r)+(r["snp"],) for r in mm if truth(r['lead']) or r["gene"]=="TPSD1"}
M=[{k:v[k] for k in ['gene','tissue','snp','pip','n_cs']} for v in results if gt(v)+(v['snp'],) in chosen]
print("MIX",len(M))
assert any(v['gene']=='ITGAD' and round(float(v["pip"]),3)==.996 for v in M)
assert any(v['gene']=='TPSD1' and round(float(v["pip"]),3)==.998 for v in M)
F.mkdir()
for f in ['sets','forest','coloc','lead_intervals','leads','matched_tracks','dosage_r2']:
    (F/(f+'.csv')).write_bytes((R/(f+'.csv')).read_bytes())
write(F/'refits.csv',refits)
write(F/'variant_annotations.csv',flags)
write(F/'forest_status.csv',forest)
for fname,rows in [('all_scans',scan),('both_priors',summ),('annotation_counts',anns),('snp_first_mix',M)]:
    write(O/(fname+'.csv'),rows)
write(O/'source_sha256.csv', [dict(file=p.as_posix(),sha256=sha(p)) for p in sorted(files)])
print("Validated",len(ab),"sets,",len(summ),"slider calls across priors and",len(ext),"extended fits")

