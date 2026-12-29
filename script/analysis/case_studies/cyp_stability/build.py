"""Run at project root. Embed the same case-study helpers used by job 66213724."""
import csv
import hashlib
from pathlib import Path
import sys
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

src=Path("script/analysis/case_studies/cyp_stability")
prior=Path("summary/analysis/cyp27_bundle_65958480_01/cyp27_v1.zip")
reference=Path("summary/analysis/cyp27_v1_66213724/all")
assert hashlib.sha256(prior.read_bytes()).hexdigest()=="dc5a8ef115a7b3bbe217c273c79dce119f8401963904bc732efbb09e6570cc06"
prefix="cyp_stability_v1/"
sha=lambda x:hashlib.sha256(x).hexdigest()
files={k:(src/k).read_text().encode() for k in ["run.R","test.R","README.md","pack.py"]}
files["run.sh"]=Path("job/analysis/cyp_stability.sh").read_text().encode()
with ZipFile(prior) as z:
    get=lambda k:z.read("cyp27_v1/"+k)
    assert dict(csv.reader((reference/"inputs.csv").open()))["release"]==hashlib.md5(get("SHA256SUMS")).hexdigest()
    for k in ["helpers.R","slider_em_utils.R","models.R","score.R","vendor/susieR_0.14.2.tar.gz"]:
        files[k]=get(k)
    # Keep the exact checks and scan reconstruction through loading both fits.
    init=get("run.R").decode().split("main <- function() {")[1].split("  results <- list()")[0]
    assert "z$input_md5" in init
    files["inputs.R"]=("read_frozen <- function() {"+init.replace("cyp27_v1_","cyp_stability_v1_")+
                       "  list(g=g,zz=zz,shared=shared,files=files,hashes=hashes,out=out,id=id)\n}\n").encode()
    # Same evaluator. The standalone engine lacks delta, so check raw dosages.
    s=get("contrast.R").decode()
    for old,new in [
        ("evaluate <- function(f,d,g,model)","evaluate <- function(f,d,g,model,slider=TRUE)"),
        ("set_audit(f,X,TRUE,g)","set_audit(f,X,slider,g)"),
        ("cs_detail(f,X,TRUE,g)","cs_detail(f,X,slider,g)"),
        ("delta=f$delta[k[i],]","delta=if(slider) f$delta[k[i],] else NULL"),
        ("tag_summary(f,X,g$tags)","tag_summary(f,X,g$tags,slider)"),
        ("free <- !f$delta_forced","free <- if(slider) !f$delta_forced else rep(FALSE,ncol(X))")]:
        assert s.count(old)==1
        s=s.replace(old,new)
    files["contrast.R"]=s.encode()
for k in ["inputs","fits","components"]:
    data=(reference/(k+".csv")).read_text().splitlines()
    rows=[r for r in data[1:] if k=="inputs" or r.startswith(('"Thyroid",','"Adrenal Gland",'))]
    assert len(rows)=={"inputs":9,"fits":32,"components":len(rows)}[k] and rows
    files["reference_"+k+".csv"]=("\n".join([data[0]]+rows)+"\n").encode()
workhorse=reference.parents[1]/"primary_refit_main_66197922"
raw=dict(csv.reader((reference/"inputs.csv").open()))
other=dict(csv.reader((workhorse/"inputs.csv").open()))
for k in ["manifest","covariates","scan/scan_core.R","scan/fit_helpers.R","scan/slide_prior_em_utils.R","input","npmle","unimodal"]:
    assert raw[k]==other["CYP4F11 "+k if k in {"input","npmle","unimodal"} else k]
data=(workhorse/"fits.csv").read_text().splitlines()
rows=[r for r in data[1:] if r.startswith(('"CYP4F11","Thyroid",','"CYP4F11","Adrenal Gland",'))
      and '"npmle","susie_1_0"' in r]
assert len(rows)==2
files["reference_workhorse.csv"]=("\n".join([data[0]]+rows)+"\n").encode()
files["SHA256SUMS"]="".join(sha(v)+"  "+prefix+k+"\n" for k,v in sorted(files.items())).encode()
dest=Path(sys.argv[1])
dest.parent.mkdir(exist_ok=True,parents=True)
with ZipFile(dest,"x") as z:
    for k,v in sorted(files.items()):
        info=ZipInfo(prefix+k,(2026,12,29,0,0,0))
        info.compress_type=ZIP_DEFLATED
        z.writestr(info,v)
with ZipFile(dest) as z:
    assert z.testzip() is None and all(z.read(prefix+k)==v for k,v in files.items())
print(dest,sha(dest.read_bytes()))
