"""One comparison table for every GTEx regional illustration (GRCh38)."""
import csv
from bisect import bisect_right
from collections import defaultdict
from pathlib import Path
from gtex_case_graphics import INK, SUB, PALE, GRID, line, rect, text, pos, sign

BED = Path('output/slider_followup_inputs/ucsc_hg38/wgEncodeRegDnaseClustered.bed')
SCORES = Path('enrichment/comparison/mix18_segdup/e1997c7d83caa2c6e82a0fcef191cbf6/tables/all/cs_scores.csv')
SOURCES = {Path("script/plot/functions/gtex_model_table.py"), BED, SCORES}
HEADERS = ("Model and CS","Lead (bp)","SNPs","Purity","PIP","Lead δ","CS δ","CS lfsr",
           "DNase","Component LBF","Lead LBF","Overlap","To SuSiE lead (bp)")
EDGES = [30,118,207,246,292,339,395,450,506,552,629,692,748,834]
DASH = "—"


def dnase_hits(ids, bed=BED):
    """Pool peaks by chromosome. BED is zero-based half-open, SNPs one-based."""
    wanted = defaultdict(set)
    for snp in ids:
        wanted[snp.split("_")[0]].add(pos(snp))
    sites = {chrom:sorted(vals) for chrom,vals in wanted.items()}
    seen, hit = set(), defaultdict(set)
    with bed.open(encoding="utf-8") as f:
        for row in f:
            chrom, a, b = row.split()[:3]
            if chrom not in sites:
                continue
            seen.add(chrom)
            v = sites[chrom]
            hit[chrom].update(v[bisect_right(v,int(a)):bisect_right(v,int(b))])
    if seen != set(wanted):
        raise ValueError("Missing chromosome in DNase BED")
    return {snp:pos(snp) in hit[snp.split("_")[0]] for snp in ids}


def annotate(rows):
    """Annotate the displayed lead and check against the independent enrichment run."""
    indexed = {(z["gene"],z["tissue"],z["model"],z["cs"]):z for z in rows}
    hits = dnase_hits({z["lead_snp"] for z in indexed.values()})
    for z in indexed.values():
        z["lead_dnase"] = hits[z["lead_snp"]]
    with SCORES.open(encoding="utf-8-sig",newline="") as f:
        for r in csv.DictReader(f):
            if r["annotation"]!="dnase_cluster_pooled" or r["lead_A"] not in ("0","1"):
                continue
            z=indexed.get((r["gene"],r["tissue"],r["model"],r["cs"]))
            if z is not None:
                assert z["n_snps"]==r["n_snps"] and abs(float(z["purity"])-float(r["purity"]))<1e-6
                assert z["lead_dnase"]==(r["lead_A"]=="1"), z["lead_snp"]


def score_label(scores):
    def show(v):
        return "unavailable" if v in ("",None,"NA") else f"{float(v):+.2f}".replace("-","−")
    if scores["npmle"] in ("",None,"NA"):
        return "2ΔELL unavailable"
    return f"2ΔELL  {show(scores['npmle'])}  (unimodal {show(scores['unimodal'])})"


def gap_to_additive(z, additive):
    """Use the matched reference first. Otherwise report a labelled geographic distance."""
    if z.get("matched")=="TRUE":
        refs = [a for a in additive if a["cs"]==z["add_cs"] and a["retained"]=="True"]
        assert len(refs)==1 and refs[0]["cs"] in z["overlap_hp"].split(",")
    else:
        refs = [a for a in additive if a["retained"]=="True"] or additive
    if not refs:
        return DASH
    distance = lambda a: abs(pos(a["lead_snp"])-pos(z["lead_snp"]))
    ref = min(refs,key=lambda a:(distance(a),a["cs"]))
    d = distance(ref)
    if z.get("gap_bp") not in ("",None):
        assert d==int(z["gap_bp"])
    return f"{ref['cs']}  {d:,}"


def model_table(cv, additive, slider, colours, *, top=677, max_depth=158, paired=True):
    """Shared CS table. Only the additive side includes low-purity sets."""
    from gtex_extension_graphics import component_bf, lead_bf, lf
    columns = list(zip(EDGES,EDGES[1:]))
    items = additive+slider
    assert items and len(items)<=7
    header_height=30
    step=min(23,(max_depth-header_height)/len(items))
    def cell(i,y,value,colour=INK,bold=False,size=10):
        left,right=columns[i]
        available=right-left-6
        font="Bold" if bold else "Regular"
        width=cv.stringWidth(value,font,size)
        if width>available:
            size=size*available/width-.02
        assert size>=8.3,(i,value,size)
        text(cv,left+5 if not i else right-4,y,value,size,colour,bold,"left" if not i else "right")
    rect(cv,30,top-header_height,804,header_height,PALE)
    for i,v in enumerate(HEADERS):
        if i in (9,12):
            title,unit = (("Component","LBF") if i==9 else ("To SuSiE","lead (bp)"))
            cell(i,top-12,title,bold=True,size=9.5)
            cell(i,top-24,unit,bold=True,size=9.5)
        else:
            cell(i,top-18,v,bold=True,size=9.6)
    for j,z in enumerate(items):
        is_add = z['model']=='additive'
        col = colours[0 if is_add else 1].get(z["cs"],"#687787")
        name = ("SuSiE   " if is_add else "Slider   ")+z['cs']+(" low" if z['retained']=="False" else "")
        overlap = z.get('overlap_hp') or ('low '+z['overlap_low'] if z.get('overlap_low') else 'None')
        forced = z.get("cs_forced_mass")=="1"
        lead = f"{pos(z['lead_snp']):,}"+("*" if z.get("lead_tied")=="TRUE" else "")
        values=[name,lead,z['n_snps'],f"{float(z['purity']):.3f}",f"{float(z['lead_pip']):.3f}",
                DASH if is_add else "Fixed 0" if z['lead_delta_forced']=='TRUE' else sign(z['lead_delta_mean']),
                DASH if is_add else "Fixed 0" if forced else sign(z['cs_delta_mean']),
                DASH if is_add or forced else lf(z['cs_lfsr']),
                "Yes" if z["lead_dnase"] else "No",component_bf(z),lead_bf(z),
                DASH if is_add or not paired else overlap,DASH if is_add or not paired else gap_to_additive(z,additive)]
        y=top-header_height-step*(j+1)
        if j%2:rect(cv,30,y,804,step,"#f7fafb")
        for i,v in enumerate(values):
            emphasis = i in (0,11)
            cell(i,y+step/2-3.4,v,col if emphasis else INK,emphasis,10.1)
        line(cv,30,y,834,y,GRID)
    note = "DNase marks a pooled peak at the lead. "
    if not paired:
        note += "No paired SuSiE fit. "
    elif additive:
        note += "Gaps use matched leads, else the nearest high-purity lead or, if none, a low-purity lead. "
    if any(z.get("lead_tied")=="TRUE" for z in items):
        note += "* Tied lead."
    if not additive and paired:
        note += "No SuSiE credible set at any purity."
    text(cv,30,y-15,note,9.6,SUB,limit=804)
    msg="Component LBF uses all candidate SNPs in the conditional fit. Lead LBF uses the displayed SNP."
    if any("†" in component_bf(z) for z in items):
        msg += "   † Reconstructed with equal SNP weights."
    elif any(lead_bf(z)==DASH for z in items):
        msg += "   A dash marks unavailable evidence."
    text(cv,30,y-29,msg,9.6,SUB,limit=804)
    return y-29
