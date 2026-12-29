"""Build the CYP4F11 and TSKS stability experiment from verified aggregate runs."""
import csv
import hashlib
import io
from pathlib import Path
import sys
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

src = Path("script/analysis/case_studies/cyp_stability_v2")
base = Path("summary/analysis")
prefix = "cyp_stability_v2/"
prior = base/"cyp_stability_66213724_01/cyp_stability_v1.zip"
cyp = base/"cyp27_v1_66213724"
main = base/"primary_refit_main_66197922"
sha = lambda data: hashlib.sha256(data).hexdigest()
assert sha(prior.read_bytes()) == "4a6246de977c1c4b1a9f3e33f8c53af64d53dab407ccb3284beb283b49cd15e6"
files = {k:(src/k).read_text(encoding="utf8").encode() for k in ("run.R","test.R","README.md","pack.py")}
files["run.sh"] = Path("job/analysis/cyp_stability_v2.sh").read_text(encoding="utf8").encode()
with ZipFile(prior) as z:
    for key in ["helpers.R","slider_em_utils.R","models.R","score.R","contrast.R",
                "vendor/susieR_0.14.2.tar.gz"]:
        files[key] = z.read("cyp_stability_v1/"+key)


def read(folder, name):
    leaf = ("all/" if folder == cyp else "") + name + ".csv"
    with ZipFile(folder/"review.zip") as z:
        data = z.read(folder.name+"/"+leaf)
    assert data == (folder/leaf).read_bytes()
    return list(csv.DictReader(io.StringIO(data.decode("utf8"))))


def table(name, rows, fields=None):
    text = io.StringIO()
    w = csv.DictWriter(text, fieldnames=fields or list(rows[0]), extrasaction="ignore", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    files["reference_"+name+".csv"] = text.getvalue().encode()


def included(row):
    return (row["gene"], row["tissue"]) in {
        ("CYP4F11","Thyroid"),("CYP4F11","Adrenal Gland"),("TSKS","Skin")}


def keep_main(row):
    if not included(row):
        return False
    return row["prior"] == "npmle" if row["model"] == "susie_1_0" else row["gene"] == "TSKS"


assert (main/"COMPLETE").read_text().strip() == "main 66197922"
assert (cyp/"COMPLETE").read_text().strip() == "66213724"
inputs = [r for r in read(main,"inputs") if not r["source"].startswith("KANK3 ") and r["source"]!="release"]
hashes = {r["source"]:r["md5"] for r in inputs}
assert len(inputs) == len(hashes) == 11
for r in read(cyp,"inputs"):
    k = r["source"]
    if k != "release":
        assert r["md5"] == hashes["CYP4F11 "+k if k in ("input","npmle","unimodal") else k]
table("inputs", inputs)

fits = [dict(gene="CYP4F11", **r) for r in read(cyp,"fits") if r["tissue"] in ("Thyroid","Adrenal Gland")]
assert len(fits)==32
for r in filter(keep_main, read(main,"fits")):
    extra = dict(r, n_cs=r["n"], n=r["n_donors"], markers=r["n_snps"])
    if r["model"]=="susie_1_0":
        extra["prior"]="standalone"
    fits.append(extra)
assert len(fits)==49
assert len({(r["gene"],r["tissue"],r["prior"],r["model"]) for r in fits})==49
table("fits",fits,("gene tissue prior model n markers n_cs iterations last_step primary_pip secondary_pip "
                   "partner_pip ell elbo converged s_status s_cs_lbf s_cs_tag_mass s_cs_purity "
                   "max_free_primary_proxy_pip distinct_tags").split())
cs = [dict(gene="CYP4F11", **r) for r in read(cyp,"components") if r["tissue"] in ("Thyroid","Adrenal Gland")]
for r in filter(keep_main, read(main,"components")):
    if r["model"]=="susie_1_0":
        r["prior"]="standalone"
    if r["hp"]=="TRUE":
        cs.append(r)
assert len(cs)==sum(int(r["n_cs"]) for r in fits)
table("components",cs,"gene tissue prior model cs lead members purity pip".split())
tags = [r for r in read(main,"tags") if included(r) and r["prior"]=="npmle" and r["model"]=="full"]
assert len(tags)==10 and {r["snp"] for r in tags if r["gene"]=="TSKS"}=={
    "chr19_49762292_T_G_b38_T","chr19_49761973_C_T_b38_C"}
table("tags",tags,"gene tissue tag snp n0 n1 n2 primary_r2".split())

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
