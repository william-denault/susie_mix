import ast
import hashlib
from pathlib import Path
import zipfile

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
BASE=ROOT/'output/slider_initialization_attempt_midway3_2026-11-17'
LIK=ROOT/'output/slider_initialization_likelihoods_midway3_2026-11-18'
DEST=ROOT/'output/slider_initialization_memory_fix_midway3_2026-11-18'
ARCHIVE=DEST.parent/'slider_initialization_memory_fix_midway3_rcc_2026-11-18.zip'

def write(path,data):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_bytes(data if isinstance(data,bytes) else data.replace('\r\n','\n').encode())

def replace(text,old,new):
    assert text.count(old)==1,old
    return text.replace(old,new)

def verify(folder):
    for line in (folder/'SHA256SUMS').read_text().splitlines():
        digest,name=line.split('  ',1)
        assert hashlib.sha256((folder/name).read_bytes()).hexdigest()==digest,name

def build():
    verify(BASE);verify(LIK)
    for name in ('runtime.py','prepare.R','report.R','resource.R','job.sh','README.txt','VALIDATION.txt'):
        write(DEST/name,(HERE/name).read_text())
    write(DEST/'baseline_runtime.py',(BASE/'runtime.py').read_bytes())
    write(DEST/'scan_baseline_SHA256SUMS',(BASE/'SHA256SUMS').read_bytes())
    for name in ('scan_core.R','plot_leads.R'):write(DEST/name,(BASE/name).read_bytes())
    for name in ('export_likelihoods.R','likelihood_helpers.R'):write(DEST/name,(LIK/name).read_bytes())
    engine=(BASE/'engine.R').read_text()
    start=engine.index('setup <- function() {');end=engine.index('worker <- function(index) {')
    engine=engine[:start]+engine[end:]  # deliberately no expression setup/reload code
    engine=replace(engine,'fingerprint <- readLines(file.path(root,"CONFIG_SHA256"),warn=FALSE)',
      'fingerprint <- readLines(file.path(root,"CONFIG_SHA256"),warn=FALSE)\ncache_root <- readLines(file.path(root,"CACHE_ROOT"),warn=FALSE)\ncache_fingerprint <- readLines(file.path(root,"CACHE_CONFIG_SHA256"),warn=FALSE)\nsource(file.path(root,"code/resource.R"),local=TRUE)')
    engine=replace(engine,'readRDS(file.path(root,"inputs/READY.rds"))','readRDS(file.path(cache_root,"inputs/READY.rds"))')
    engine=replace(engine,'identical(ready$config_sha256,fingerprint)','identical(ready$config_sha256,cache_fingerprint)')
    engine=replace(engine,'input_path <- file.path(root,"inputs/genes",','input_path <- file.path(cache_root,"inputs/genes",')
    engine=replace(engine,'readRDS(file.path(root,"inputs/covariates.rds"))','readRDS(file.path(cache_root,"inputs/covariates.rds"))')
    engine=replace(engine,'    datadir <- ready$datadir','    datadir <- ready$datadir\n    plink_memory <- scan_plink_memory(directory)')
    engine=replace(engine,'"--memory","4000"','"--memory",as.character(plink_memory),"require"')
    engine=replace(engine,'on.exit(unlink(Sys.glob(paste0(prefix,".*"))),add=TRUE)',
      'on.exit({\n      if(file.exists(paste0(prefix,".log")))file.copy(paste0(prefix,".log"),file.path(directory,"plink.log"),overwrite=TRUE)\n      unlink(Sys.glob(paste0(prefix,".*")))\n    },add=TRUE)')
    engine=replace(engine,'  setup()','  stop("Expression setup is disabled: this repair reuses the frozen cache")')
    write(DEST/'engine.R',engine)
    agg=(BASE/'aggregate.R').read_text()
    agg=replace(agg,'aggregate_initialization <- function(root) {','aggregate_initialization <- function(root,report_root,cache_root) {')
    agg=replace(agg,'file.path(root,"gene_outcomes.csv")','file.path(report_root,"gene_outcomes.csv")')
    agg=replace(agg,'file.path(root,"inputs/genes.csv")','file.path(report_root,"inputs/genes.csv")')
    agg=replace(agg,'file.path(root,"inputs/genes",','file.path(cache_root,"inputs/genes",')
    agg=replace(agg,'summary <- file.path(root,"summary")','summary <- file.path(report_root,"summary")')
    agg=replace(agg,'plot_initialization(root)','plot_initialization(report_root)')
    agg=agg[:agg.index('if(sys.nframe()==0L)')]
    write(DEST/'aggregate.R',agg)
    for action,mode in (('start','start'),('status','status'),('resume','resume'),('launch_full','full')):
        write(DEST/(action+'.sh'),'#!/usr/bin/env bash\nset -euo pipefail\ncd -- "$(dirname -- "${BASH_SOURCE[0]}")"\nsha256sum -c SHA256SUMS >/dev/null\nexec python3 runtime.py '+mode+' "$@"\n')
    for path in (HERE/'tests').glob('*'):
        if path.is_file():write(DEST/'tests'/path.name,path.read_text())
    for name in ('runtime.py','baseline_runtime.py'):ast.parse((DEST/name).read_text(),feature_version=(3,6))
    files=sorted(p for p in DEST.rglob('*') if p.is_file() and p.name!='SHA256SUMS' and '__pycache__' not in p.parts)
    write(DEST/'SHA256SUMS',''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.relative_to(DEST).as_posix()+'\n' for p in files))
    with zipfile.ZipFile(ARCHIVE,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for p in files+[DEST/'SHA256SUMS']:
            info=zipfile.ZipInfo(DEST.name+'/'+p.relative_to(DEST).as_posix());info.create_system=3
            info.external_attr=(0o100755 if p.suffix=='.sh' else 0o100644)<<16
            info.compress_type=zipfile.ZIP_DEFLATED;z.writestr(info,p.read_bytes())
    with zipfile.ZipFile(ARCHIVE) as z:assert z.testzip() is None
    print(ARCHIVE);print('SHA256 '+hashlib.sha256(ARCHIVE.read_bytes()).hexdigest())

if __name__=='__main__':build()
