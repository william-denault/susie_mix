"""Create two separate reproducible RCC releases from physical sources."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

BASE = Path("script/analysis/slider")
OLD = Path("script/analysis_slider_npmle_unimod")
RUNTIME = Path("slider_fit_npmle_unimod/runtime")
RAW = Path("data/slider_enrichment_coloc/raw")


def read(p):
    if any(q.is_symlink() or getattr(q,"is_junction",lambda:False)() for q in (p,*p.parents)):
        raise ValueError(f"Nonphysical source: {p}")
    b = p.read_bytes()
    return b if p.suffix==".gz" else b.replace(b"\r\n",b"\n")


def change(b,before,after):
    if before.encode() not in b:
        raise ValueError("Unexpected deployed code: "+before)
    return b.replace(before.encode(),after.encode())


def core_panel(engine, files):
    releases=json.loads(files[engine/"gwas_resume/releases.json"])
    rows=[]
    for name in ("gwas","biomarker"):
        registry=files[engine/"gwas_support"/("coloc_"+name+"_sources.json")]
        for s in json.loads(registry)["sources"]:
            if (s.get("primary_eligible") is True and s.get("ancestry")=="EUR"
                    and not s.get("terms") and not s.get("post")):
                patch=releases.get(s["trait_id"],{})
                rows.append(dict(s,study=s.get("accession") or s.get("study"),
                                 md5=patch.get("md5",s.get("md5"))))
    if len({s["trait_id"] for s in rows})!=47:
        raise ValueError("Core registry changed")
    buf=io.StringIO()
    writer=csv.DictWriter(buf,fieldnames="trait_id trait consortium study build ancestry trait_type n_fallback source_page url md5".split(),
                          extrasaction="ignore",delimiter="\t",lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buf.getvalue().encode()


def engine(app,gwas):
    folder = app/"engine"
    names = ["followup.R","followup_coloc.R","followup_inputs.R","followup_fits.R",
             "followup_pip.R","followup_enrichment.R"]
    files = {folder/name:read(OLD/name) for name in names}
    for name in ("slider_em_utils.R","agreement_functions.R"):
        files[folder/name] = read(RUNTIME/name)
    f = folder/"followup.R"
    files[f] = change(change(files[f],OLD.as_posix(),folder.as_posix()),
                      'file.path(fu_home, "runtime", c(', 'file.path(fu_code, c(')
    tests = ["test_followup_"+s+".R" for s in ("fits","enrichment","pip","coloc","pipeline")]
    if gwas:
        # A small panel can finish with valid fit records but no assessable pair.
        # Retain integrity checks and fail on invalid fit / BF inputs in that case.
        files[f] = change(files[f],
            '    stop("No eligible coloc pairs. Inspect regions.csv, signal_counts.csv and any coloc_audit.csv.")\n'
            '  if (plan$mode != "enrichment") {\n    coverage <-',
            '    if (!totals$comparable[1] || totals$invalid_fit_regions[1] > 0) {\n'
            '      stop("No eligible pairs and incomplete expression fits. Inspect regions.csv.")\n'
            '    } else warning("No eligible pairs. Inspect regions.csv and coloc_audit.csv.")\n'
            '  if (plan$mode != "enrichment" && totals$coloc_pairs[1] > 0) {\n    coverage <-')
        for name in ("gwas_pipeline.R","finemap_gwas.R","prepare_gwas_stats.py","prepare_gwas_ld.py",
                     "gwas_support/download_coloc_gwas.py","gwas_support/coloc_gwas_sources.json",
                     "gwas_support/coloc_biomarker_sources.json","gwas_resume/recover.py","gwas_resume/releases.json",
                     "tests/test_prepare_gwas_stats.py","tests/test_prepare_gwas_ld.py"):
            files[folder/name] = read(OLD/name)
        f = folder/"gwas_pipeline.R"
        files[f] = change(files[f],OLD.as_posix(),folder.as_posix())
        # Keep all pointers within this run rather than publishing to the starter run.
        files[f] = change(files[f],"tmpdir = plan$root","tmpdir = run")
        files[f] = change(files[f],'file.path(plan$root, "latest_gwas.txt")','file.path(run, "latest_gwas.txt")')
        files[f] = change(files[f],
            'if (!nrow(ok)) stop("No usable GWAS signals. Inspect gwas_audit.csv before running coloc.")',
            'if (!nrow(ok)) {\n    writeLines("{}",file.path(run,"zero_components.json"))\n'
            '    message("No GWAS components. See gwas_counts.csv")\n    return(invisible(NULL))\n  }')
        tests.extend(["test_gwas_pipeline.R","test_finemap_gwas.R"])
    else:
        files[folder/"download_coloc_gwas.py"] = read(OLD/"gwas_support/download_coloc_gwas.py")
        files[folder/"delta_groups.R"] = read(BASE/"delta_groups.R")
    for name in tests:
        b = read(OLD/"tests"/name)
        for old in (OLD,RUNTIME):
            b = b.replace(old.as_posix().encode(),folder.as_posix().encode())
        if name=="test_gwas_pipeline.R":
            b = change(b,'file.path(root,"latest_gwas.txt")','file.path(run,"latest_gwas.txt")')
        files[folder/"tests"/name] = b
    return files


def bundle(out,gwas):
    app = BASE/("gwas_coloc" if gwas else "expanded_enrichment")
    filename = "slider_gwas_coloc" if gwas else "slider_expanded_enrichment"
    files = engine(app,gwas)
    def add(p):
        files[p] = read(p)
    add(Path("job/enrichment")/(filename+".sh"))
    if gwas:
        files[app/"core47.tsv"]=core_panel(app/"engine",files)
        for name in ("core_stats.py","workflow.py","test_workflow.py","README.md"):
            add(app/name)
        for name in ("transfer.py","panels.py","build_panukb.py","panukb_207.tsv","README.md","test_panels.py"):
            add(BASE/"gwas_panels"/name)
        for name in ("report.R","tables.R","README.md","test.R"):
            add(BASE/"coloc_report"/name)
    else:
        add(Path("script/plot/enrichment/slider_expanded.R"))
        for name in ("analysis.R","eqtl.py","review.R","tracks.py","encode_v4.json",
                     "package_review.py","README.md","test_fixture.R","test_tracks.py"):
            add(app/name)
        add(RAW/"chains/hg19ToHg38.over.chain.gz")
        add(RAW/"annotations/mpra/zenodo_15297965/mpra_meta.txt.gz")
        src = RAW/"annotations/eqtl_catalogue_r7"
        add(src/"sources.csv")
        for i in (75,85,90,373,544):
            add(src/f"QTD{i:06}.credible_sets.tsv.gz")
    hashes = "".join(f"{hashlib.sha256(files[p]).hexdigest()}  {p.as_posix()}\n" for p in sorted(files))
    files[app/"SHA256SUMS.txt"] = hashes.encode()
    zpath = out/(filename+"_rcc.zip")
    with ZipFile(zpath,"x") as z:
        for p in sorted(files):
            info = ZipInfo(p.as_posix(),date_time=(1980,1,1,0,0,0))
            info.create_system=3
            info.external_attr=(0o100755 if p.suffix==".sh" else 0o100644)<<16
            z.writestr(info,files[p],compress_type=ZIP_DEFLATED,compresslevel=5)
    with ZipFile(zpath) as z:
        if len(z.namelist())!=len(files) or any(z.read(p.as_posix())!=v for p,v in files.items()):
            raise ValueError("Archive verification failed")
    print(zpath,len(files),"files",zpath.stat().st_size,"bytes")
    return zpath


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("out",type=Path)
    args=ap.parse_args()
    args.out.mkdir(parents=True,exist_ok=False)
    outputs = [bundle(args.out,v) for v in (True,False)]
    (args.out/"SHA256SUMS.txt").write_bytes("".join(
        f"{hashlib.sha256(f.read_bytes()).hexdigest()}  {f.name}\n" for f in outputs).encode())
