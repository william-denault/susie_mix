"""Build from the original sources at the project root. No private inputs."""
import argparse
import hashlib
from pathlib import Path
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

src=Path("script/analysis/case_studies/primary_refit")
old=Path("script/analysis_slider_npmle_unimod")
sim=Path("script/simulation_slider_small_delta")
def bytes_lf(p):
    return p.read_text(encoding="utf-8-sig").encode("utf-8")

def helpers():
    # Include the working functions unchanged, without unrelated command-line drivers.
    blocks=[]
    def use(p,a,b):
        text=bytes_lf(p).decode("utf-8")
        body=text[text.index(a):text.index(b,text.index(a))].rstrip()
        blocks.append("# From "+p.as_posix()+"\n"+body+"\n")
    use(old/"case_panels.R","cp_load_inputs <-","# Same two coefficients")
    use(src.parent/"kank3_additive/refit.R","check_slider <-","model_summary <-")
    use(src.parent/"lbf/export.R","same <-","read_reference <-")
    use(src.parent/"lbf/export.R","component_bf <-","get_fit <-")
    use(Path("script/analysis/slider_secondary_refit.R"),"sr_fitter <-","# Assign refitted sets")
    use(sim/"paired/purity.R","sd_unfiltered_sets <-","sd_audit_sets <-")
    use(sim/"fit_models.R","sd_library_dirs <-","sd_check_purity <-")
    return "\n".join(blocks).encode("utf-8")

def build(dest):
    names="README.md targets.csv run.R models.R score.R subsample.R test.R pack.py".split()
    files={name:bytes_lf(src/name) for name in names}
    files["helpers.R"]=helpers()
    files["run.sh"]=bytes_lf(Path("job/analysis/primary_refit.sh"))
    files["slider_em_utils.R"]=bytes_lf(old/"slider_em_utils.R")
    vendor="vendor/susieR_0.14.2.tar.gz"
    files[vendor]=(sim/vendor).read_bytes()
    files["SHA256SUMS"]="".join(hashlib.sha256(b).hexdigest()+"  primary_refit/"+k+"\n"
                                for k,b in sorted(files.items())).encode("ascii")
    with ZipFile(dest,"x") as z:
        for name,b in sorted(files.items()):
            info=ZipInfo("primary_refit/"+name,(2026,12,29,0,0,0))
            info.compress_type=ZIP_DEFLATED
            z.writestr(info,b)
    with ZipFile(dest) as z:
        assert z.testzip() is None and all(z.read("primary_refit/"+k)==b for k,b in files.items())
    print(dest,dest.stat().st_size,hashlib.sha256(dest.read_bytes()).hexdigest())

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("dest",type=Path,nargs="?",default=Path("primary_refit.zip"))
    build(parser.parse_args().dest)
