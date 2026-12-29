"""Make a stand-alone GTEx evidence table from the concordance export."""
from pathlib import Path
from html import escape
import csv
import sys

def load(src, name):
    with (src/(name+".csv")).open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))

def fmt(x):
    return ("&lt;0.001" if float(x)<0.001 else f"{float(x):.3f}") if x else "–"

def pos(s):
    return f"{int(s.split('_')[1]):,}"

def table(head,rows,caption):
    return ('<div class="scroll"><table><caption>'+caption+'</caption><thead><tr>'+
            ''.join('<th scope="col">'+h+'</th>' for h in head)+'</tr></thead><tbody>'+
            ''.join('<tr><th scope="row">'+r[0]+'</th>'+''.join('<td>'+str(v)+'</td>' for v in r[1:])+
                    '</tr>' for r in rows)+'</tbody></table></div>')

def pip(r,id):
    v=r[id+"_pip"]
    if not v:
        return "–"
    return f'<span class="bar" style="--width:{float(v)*100:.1f}%">{fmt(v)}</span>'

def panel(m,ts,p,s):
    primary={r["tissue"]:r for r in p if r["model"]==m}
    sec={r["tissue"]:r for r in s if r["model"]==m}
    add={r["tissue"]:r for r in p if r["model"]=="additive"}
    base={r["tissue"]:r for r in s if r["model"]=="additive"}
    rows=[]
    for t in ("Thyroid","Adrenal Gland","Lung","Skin","Nerve"):
        r=sec[t]
        hit=pos(r["lead"])
        rows.append([t,r["donors"],f'<strong>{hit}</strong>' if hit=="15,917,047" else hit,
                     r["size"],pip(r,"15917047"),pip(r,"15941423"),fmt(r["cs_lfsr"]),
                     pos(base[t]["lead"]) if t in base else "Neither SNP"])
    t1=table(["Tissue","Donors","Slider lead (bp)","SNPs","PIP at 15,917,047","PIP at 15,941,423","CS lfsr","SuSiE lead (bp)¹"],rows,
             "Where the two thyroid secondary SNPs recur")
    rows=[]
    for t in ("Small Intestine","Breast","Esophagus"):
        a,b=add[t],primary[t]
        rows.append([t,b["donors"],a["size"],fmt(a["purity"]),b["size"],fmt(b["purity"]),
            fmt(a["primary_pip"]),fmt(b["primary_pip"])])
    t2=table(["Tissue","Donors","SuSiE SNPs","Purity","Slider SNPs","Purity","SuSiE PIP","Slider PIP"],rows,
             "The same primary lead crosses the purity cutoff in three tissues")
    rows=[]
    key=lambda x:(x["tissue"] not in primary,float(primary.get(x["tissue"],{}).get("delta",0)))
    for x in sorted(ts,key=key):
        t=x["tissue"]
        r=primary.get(t)
        cs=x["additive_high_purity"]+" → "+x[m+"_high_purity"]
        pre=x["additive_sets"]+" → "+x[m+"_sets"]
        if r:
            delta=float(r["delta"])
            tag="call" if float(r["lfsr"])<.05 else ""
            d=f'<span class="bar neg {tag}" style="--width:{-100*delta:.1f}%">{delta:.3f}</span>'
            b=next(z["beta"] for z in p if z["tissue"]==t and z["model"]=="npmle")
            info=[r["n2"],fmt(r["primary_pip"]),f"{float(b):.3f}",d,fmt(r["lfsr"])]
        else:
            info=["–"]*5
        rows.append([escape(t),x["donors"],pre,cs,*info,f'{float(x[m+"_2delta_ell"]):+.1f}'])
    n=sum(float(r["lfsr"])<.05 for r in primary.values())
    assert len(primary)==20 and len(rows)==27 and len(sec)==5
    t3=table(["Tissue","Donors","Reported CSs","Purity > 0.5","G/G","Lead PIP","β (NPMLE)","δ at 15,934,939","SNP lfsr","2ΔELL"],rows,
             "All 27 tissues ordered by the primary SNP’s posterior mean δ")
    return f"""<section id="{m}">
    <p class="key">The same G allele at 15,934,939 has negative β and δ estimates in all 20 tissues where it leads a Slider set.
    In {n} of those tissues, the SNP δ lfsr is below 0.05.</p>
    {t1}
    <p>¹ The last column gives the additive lead of a set containing either thyroid candidate.
    A dash means that the SNP falls outside the reported set. Thyroid and adrenal gland share the lead.
    Only 15,941,423 lies in all five sets. In adrenal gland each thyroid candidate has four counted-allele
    homozygotes, so the fit fixes both δ values at zero. No secondary set in the table reaches CS δ lfsr &lt; 0.10.</p>
    {t2}
    <p>All three tissues have one reported set per method at 15,934,939. The counts change after applying
    the strict purity cutoff. Small intestine has 20 G/G donors at this SNP. Neither thyroid secondary SNP appears in its set.</p>
    {t3}
    <p>Arrows go from additive SuSiE to the selected Slider prior. Reported counts use each export’s native settings.
    The middle columns describe only the 20 occurrences of the shared primary lead. Darker bars have δ lfsr &lt; 0.05.
    The NPMLE β is shown for orientation in both views. The last column gives twice the difference in expected log likelihood
    for the whole region. Donors can contribute to several tissues. Set overlap and sign agreement are descriptive.</p>
    </section>"""

def main(suffix):
    assert suffix.isdigit()
    src=Path("summary/analysis/cyp4f11_concordance_65958480_"+suffix)
    dest=Path("html_reports/gtex/lead_dnase")/("CYP4F11_concordance_"+suffix+".html")
    data=[load(src,k) for k in ("tissues","primary","secondary")]
    content="".join(panel(m,*data) for m in ("npmle","unimodal"))
    with dest.open("x",encoding="utf8") as f:
        f.write("""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>CYP4F11 across 27 GTEx tissues</title>
<style>
body{color:#19334a;background:white;font:16px/1.48 system-ui,sans-serif;margin:2rem auto;padding:0 4%;max-width:1160px}
h1{font:600 clamp(30px,4.5vw,48px)/1.1 Georgia,serif;letter-spacing:-1px;margin:10px 0}
small,strong,.call{color:#006953;font-weight:700}
label{display:inline-block;padding:6px 1em 6px 4px;cursor:pointer}
input{accent-color:#006953}
input:checked+label{font-weight:700}
#a:checked~#unimodal,#b:checked~#npmle{display:none}
p{max-width:92ch;color:#44596d;font-size:14px;margin:10px 0 22px}
.key{font-size:18px;color:#19334a;padding:12px 0 12px 16px;border-left:4px solid #168877}
.scroll{overflow-x:auto}
table{font-size:14px;font-variant-numeric:tabular-nums;border-collapse:collapse;width:100%}
th,td{text-align:right;padding:7px 9px;border-bottom:1px solid #dbe4e7;white-space:nowrap}
th{font-weight:600}
thead th{background:#eff6f6;font-size:13px}
th:first-child{text-align:left}
tr:hover{background:#f6faf8}
caption{font-size:20px;text-align:left;font-weight:650;margin:8px 0}
.bar{display:block;padding:2px 5px;min-width:90px;background:linear-gradient(to right,#cdeee4 var(--width),transparent var(--width))}
.neg{background:linear-gradient(to left,#e5e9f0 var(--width),transparent var(--width))}
.neg.call{background:linear-gradient(to left,#cdeee4 var(--width),transparent var(--width))}
@media print{body{padding:0;margin:0}th,td,thead th{font-size:9px;padding:4px}.bar{min-width:0}
.scroll{overflow:visible}.scroll:nth-of-type(3){break-before:page}tr{break-inside:avoid}}
</style>
<small>GTEx v8 &nbsp; / &nbsp; chr19 &nbsp; / &nbsp; GRCh38</small>
<h1>CYP4F11 across 27 tissues</h1>
<input id="a" type="radio" name="prior" checked><label for="a">Slider NPMLE</label>
<input id="b" type="radio" name="prior"><label for="b">Slider unimodal</label>"""+content+
        "<p>Source &nbsp; "+src.as_posix()+" &nbsp; · &nbsp; Saved GTEx fits before constrained refitting.</p></html>")
    print(dest)
if __name__=="__main__":
    main(sys.argv[1])
