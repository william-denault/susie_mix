"""Build an isolated add-on to the project bundle. No private data or cached fits."""
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
from hashlib import sha256
import argparse

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("--segdup",action="store_true",help="Recompute all four models with and without the segmental duplication mask")
masked=parser.parse_args().segdup
release="enrich_segdup" if masked else "enrich_mix18"

src=Path(__file__).resolve().parent
root=src.parents[2]
def data(path):
    return path.read_bytes().replace(b"\r\n", b"\n")

files={name:data(src/name) for name in ("analysis.R","summaries.R","run.R","test_archive.R","README.md")}
files["run.sh"]=data(root/"job/enrichment/mix18_report.sh")
if masked:
    for name in ("slider_reader.R","mpra.R","segdup.R","segdup_report.R",
                 "test_slider_reader.R","test_mpra.R","test_segdup.R"):
        files[name]=data(src/name)
    files["README.md"]=data(src/"SEG_DUP.md")
    files["run.sh"]=files["run.sh"].replace(b"engine=enrich_mix18",b"engine=enrich_segdup")
files["run_iteration18.R"]=data(root/"script/generate_summary/susie_mix/run_iteration18.R")
helper=data(root/"script/analysis/fit_mix_expression_plot_utils.R")
line=b"gene_results <- readRDS(result_file)"
assert helper.count(line)==1
files["phenotype.R"]=helper.replace(line,b"gene_results <- NULL  # baseline already loaded and checked by em_join_gene")
target=root/(release+".zip")
files["SHA256SUMS"]="".join(sha256(val).hexdigest()+"  "+release+"/"+key+"\n" for key,val in sorted(files.items())).encode()
with ZipFile(str(target),"w",ZIP_DEFLATED) as z:
    for key,value in sorted(files.items()):
        z.writestr(release+"/"+key,value)
with ZipFile(str(target)) as z:
    assert z.testzip() is None and all(z.read(release+"/"+key)==v for key,v in files.items())
print(target, target.stat().st_size, sha256(target.read_bytes()).hexdigest())
