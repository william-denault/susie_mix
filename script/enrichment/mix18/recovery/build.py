"""Build the additive eligibility repair for the deployed GTEx study only."""
from pathlib import Path
from hashlib import sha256
from zipfile import ZipFile, ZIP_DEFLATED

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
BUNDLE = "mix18_recover"


def data(path):
    return path.read_bytes().replace(b"\r\n", b"\n")


def driver():
    # Keep the archived statistical code and its original input signature
    # unchanged. The three repair sources below create a separate run key.
    source = data(HERE.parent/"run.R")
    assert sha256(source).hexdigest() == "abb86aaf33a0a86dd0ed39753301e462a8821b0ba42b01cce59dd91ca81a51dc"
    s = source.decode()
    def replace(before, after):
        nonlocal s
        assert s.count(before) == 1, before
        s = s.replace(before, after)

    replace(next(l for l in s.splitlines() if l.startswith("engine <- ")),
            '''engine <- normalizePath("enrich_segdup",mustWork=TRUE)
repair <- normalizePath("mix18_recover",mustWork=TRUE)
source(file.path(repair,"recovery.R"))''')
    replace('c("preflight","pilot","run","combine")','c("preflight","audit","run","combine")')
    replace("Use preflight, pilot, run worker workers, combine.", "Use preflight, audit, run worker workers, combine.")
    replace('key <- unname(tools::md5sum(f))',
            '''old_stamp <- stamp
if (!identical(unname(tools::md5sum(f)),rc_parent))
  stop("Original run signature changed. Check source and annotation files before migrating.")
extra_files <- file.path(repair,c("run.R","recovery.R","run.sh"))
signature <- c(signature,tools::md5sum(extra_files))
stopifnot(!anyNA(signature))
stamp <- c(stamp,unname(tail(signature,length(extra_files))))
writeLines(stamp,f)
key <- unname(tools::md5sum(f))
stopifnot(key!=rc_parent)
if (action!="preflight" && Sys.getenv("MIX18_KEY")!=key) stop("Wrong recovery key.")''')
    replace('  message("Preflight passed. No jobs submitted.")',
            '''  prev <- file.path(dirname(summary_dir),rc_parent,"chunks",sprintf("chunk_%03d.rds",chunks))
  if (sum(file.exists(prev))!=100L) stop("Expected 100 parent chunks. Check the previous run.")
  stopifnot(all(file.exists(file.path(dirname(result),"logs",sprintf("mx18_65717572_%d.log",1:64)))))
  message("Verified parent run and 100 checkpoint paths. Full validation runs in the audit job.")
  cat("MIX18_KEY=",key,"\\n",sep="")''')
    replace('if (action=="combine") {',
            '''if (action=="audit") {
  rc_audit(context,run,support,stamp,old_stamp,summary_dir,result)
  quit(status=0)
}
plan <- rc_read(summary_dir,stamp,manifest,support)
if (action=="combine") {''')
    replace('  mix18_export(if(masked) sd_base(rows)',
            '''  rc_check(rows,manifest$gene,support)
  mix18_export(if(masked) sd_base(rows)''')
    replace('  writeLines(stamp,file.path(tab,"sources.txt"))',
            '''  writeLines(stamp,file.path(tab,"sources.txt"))
  audits <- c("gene_eligibility.csv","checkpoint_sources.csv","worker_failures.csv")
  stopifnot(all(file.copy(file.path(result,"recovery",audits),tab,overwrite=TRUE)))
  # Only the local audit keeps the raw R error messages.
  stopifnot(file.copy(file.path(repair,"README.md"),file.path(tab,"recovery.md"),overwrite=TRUE))''')
    replace('  report <- file.path(result,"review.zip")',
            '''  target <- file.path(result,"review.zip")
  stopifnot(!file.exists(target))
  report <- tempfile(tmpdir=result,fileext=".zip")''')
    replace('  message("Transfer ",report)',
            '''  stopifnot(file.rename(report,target))
  message("Transfer ",target)''')
    start = s.index('if (action=="pilot") {')
    end = s.index('dir.create(dirname(path(1))',start)
    s = s[:start] + s[end:]
    replace('  tables <- mix18_bind(lapply(genes(i),process))',
            '''  tables <- mix18_bind(lapply(genes(i),rc_process,plan=plan,process=process))
  rc_check(tables,genes(i),support)''')
    return s.encode()


def build():
    files = {"run.R":driver(), "recovery.R":data(HERE/"recovery.R"),
             "run.sh":data(ROOT/"job/enrichment/mix18_recover.sh"),
             "check_progress.py":data(ROOT/"job/maintenance/check_progress.py"),
             "README.md":data(HERE/"README.md")}
    # Both immutable releases are needed to reuse chunks and launch the
    # follow-up. Their own manifests check the individual deployed files.
    prior = {"enrich_segdup/SHA256SUMS":"20dbe91357cbfb6ea397355f60a9c3b35582b8d078d88a55f878d067de428c8f",
             "mix18_followup/SHA256SUMS":"9a5a231087aae247e19709dbe524afbc64ba1776d90426bf8f6849c8f66182be"}
    for bundle, name in [("rcc_update_segdup.zip","enrich_segdup/SHA256SUMS"),
                         ("mix18_followup.zip","mix18_followup/SHA256SUMS")]:
        with ZipFile(ROOT/bundle) as z:
            assert sha256(z.read(name)).hexdigest()==prior[name]
    prior.update({BUNDLE+"/"+n:sha256(payload).hexdigest() for n,payload in files.items()})
    files["SHA256SUMS"] = "".join(d+"  "+p+"\n" for p,d in sorted(prior.items())).encode()
    dest = ROOT/(BUNDLE+".zip")
    with ZipFile(dest,"w",ZIP_DEFLATED) as z:
        for name,v in files.items():
            z.writestr(BUNDLE+"/"+name,v)
    with ZipFile(dest) as z:
        assert z.testzip() is None
        for name,v in files.items():
            assert z.read(BUNDLE+"/"+name)==v
    print(dest, dest.stat().st_size, sha256(dest.read_bytes()).hexdigest())


if __name__=="__main__":
    build()
