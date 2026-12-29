"""Bounded Slurm waves for the three independent GWAS panels."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import uuid
from zipfile import ZipFile, ZIP_DEFLATED

APP = Path("script/analysis/slider/gwas_coloc")
ENGINE = APP / "engine"
PANELS = APP.parent / "gwas_panels/panels.py"
REPORT = APP.parent / "coloc_report/report.R"
LAUNCH = Path("job/enrichment/slider_gwas_coloc.sh").resolve()
SCAN = Path("slider_fit_npmle_unimod/current")
ENV = os.environ
DEFAULT = {
    "core47":"all",
    "panukb":"panukb_biomarkers_30600,panukb_biomarkers_30710,panukb_continuous_30150,"
             "panukb_continuous_30040,panukb_icd10_e11,panukb_icd10_i25",
    "finngen":"finngen_i9_chd,finngen_g6_alzheimer,finngen_t2d,finngen_m13_rheuma"}
SETTINGS = dict(FU_METHODS="npmle", FU_WORKERS="48", FU_PARALLEL="8", GWAS_PARALLEL="6",
                GWAS_SHARDS="1", GWAS_SCREEN_P="5e-8", GWAS_MAX_S="0.1", GWAS_MIN_LD_FRAC=".8",
                GWAS_MAX_SNPS="10000", GWAS_PADDING="100000", GWAS_LD_BFILE="",
                GWAS_LD_ANCESTRY="", GWAS_LD_BUILD="", GWAS_LD_KEEP="", GWAS_PLINK2="",
                GWAS_CHROMS=",".join(map(str,range(1,23))), SCALE_BATCH="4")


def ensure(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run(*args, capture=False, env=None):
    r = subprocess.run(list(map(str,args)), stdout=subprocess.PIPE if capture else None,
                       text=True, check=True, env=env)
    if capture:
        return r.stdout.strip()


def save(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="w", dir=path.parent, delete=False, encoding="utf8") as out:
        json.dump(value,out,indent=2)
        out.write("\n")
    Path(out.name).replace(path)


def read(path):
    return json.loads(path.read_text(encoding="utf8"))


def table(path, header, values, delimiter="\t"):
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="w", dir=path.parent, newline="", delete=False, encoding="utf8") as f:
        writer = csv.writer(f, delimiter=delimiter, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(values)
    Path(f.name).replace(path)


def catalog(panel):
    if panel == "core47":
        ids = run(sys.executable, ENGINE/"prepare_gwas_stats.py","--list",capture=True).splitlines()
        ensure(len(ids)==47, "Expected 47 registered automatic GWAS")
    else:
        ids = run(sys.executable, PANELS,"--panel",panel,"--list",capture=True).splitlines()
    ensure(ids and len(set(ids)) == len(ids) and all(re.fullmatch("[a-z0-9_]+",x) for x in ids),
           "Invalid trait list")
    return ids


def stats_command(panel, root, t):
    adapter = [APP/"core_stats.py"] if panel=="core47" else [PANELS,"--panel",panel]
    return [sys.executable,"-u",*adapter,"--root",root,"--trait",t]


def selection(panel):
    available = catalog(panel)
    raw = ENV.get("GWAS_TRAITS", DEFAULT[panel])
    traits = available if raw == "all" else raw.split(",")
    unknown = set(traits)-set(available)
    ensure(not unknown and len(set(traits)) == len(traits), f"Unsupported or duplicate traits {sorted(unknown)}")
    cfg = {k:ENV.get(k,v) for k,v in SETTINGS.items()}
    ensure(cfg["FU_METHODS"] in ("npmle","both"),"FU_METHODS must be npmle or both")
    chromosomes = cfg["GWAS_CHROMS"].split(",")
    ensure(len(set(chromosomes))==len(chromosomes) and set(chromosomes)<=set(SETTINGS["GWAS_CHROMS"].split(",")),
           "Use distinct autosomes 1 to 22")
    for k,limit in [("SCALE_BATCH",8),("GWAS_SHARDS",8),("FU_WORKERS",192),
                    ("GWAS_PARALLEL",64),("FU_PARALLEL",64)]:
        ensure(1<=int(cfg[k])<=limit,f"{k} must be 1 to {limit}")
    ensure(len(chromosomes)*int(cfg["GWAS_SHARDS"])*int(cfg["SCALE_BATCH"])<=500,
           "Reduce SCALE_BATCH or GWAS_SHARDS to keep the fit array below 501 tasks")
    if cfg["GWAS_LD_BFILE"]:
        ensure(cfg["GWAS_LD_BUILD"]=="GRCh38" and cfg["GWAS_LD_ANCESTRY"]=="EUR",
               "External LD requires GWAS_LD_BUILD=GRCh38 and GWAS_LD_ANCESTRY=EUR")
        for chrom in chromosomes:
            prefix = cfg["GWAS_LD_BFILE"].replace("{chr}",chrom)
            for ext in (".bed",".bim",".fam"):
                ensure(Path(prefix+ext).is_file(), "Missing "+prefix+ext)
    else:
        ensure(not cfg["GWAS_LD_KEEP"],"Specify GWAS_LD_BFILE to use GWAS_LD_KEEP")
        print("LD: 525-person 1000 Genomes EUR reference. External-panel results are exploratory.", file=sys.stderr)
    return traits,cfg


def verify_files():
    required = [SCAN/"manifest.rds",SCAN/"SCAN_COMPLETE.rds", Path("results")]
    for p in required:
        ensure(p.exists() and (p.is_dir() or p.stat().st_size),f"Missing original scan input {p}")
    for m in ("npmle","unimodal") if ENV["FU_METHODS"]=="both" else ("npmle",):
        ensure((SCAN/m/"iteration_001/results").is_dir(), f"Missing {m} fits")


def layout(panel):
    run_id = ENV.get("SCALE_RUN",panel+"_v1")
    ensure(re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_-]{0,60}",run_id),"Invalid SCALE_RUN")
    root = Path(ENV.get("FU_INPUT","data/slider_enrichment_coloc")).resolve()
    return root,root/"runs"/"expanded_coloc"/panel/run_id


def work_env(config,root):
    ENV.update(config)
    ENV.update(FU_INPUT=str(root), PANEL_GWAS_CODE=str(ENGINE.resolve()), FU_BOOTSTRAP="1000",
               FU_ANNOTATION_MASS="0.8",FU_MIN_SNPS="100", FU_MIN_MASS=".9", FU_MPRA="0",
               FU_P1="0.0001", FU_P2="0.0001", FU_P12="0.00001", FU_H4=".8")
    ENV.pop("GWAS_TRAITS",None)


def identity(panel,root,cfg,traits):
    spec = dict(panel=panel,project=str(Path.cwd()),root=str(root),settings=cfg,traits=traits,
                release=sha(APP/"SHA256SUMS.txt"),scan=sha(SCAN/"manifest.rds"),
                gate=sha(SCAN/"SCAN_COMPLETE.rds"))
    if panel=="finngen":
        spec["manifest"]=sha(ENV["FINNGEN_MANIFEST"])
    return spec


def verified_spec(folder):
    spec = read(folder/"plan.json")
    root = Path(spec["root"])
    ensure(spec==identity(spec["panel"],root,spec["settings"],spec["traits"]),
           "The scan, code, project path or FinnGen manifest changed. Choose a fresh SCALE_RUN.")
    work_env(spec["settings"],root)
    return spec


def enqueue(folder, wave, stage, mem, array=None, deps=()):
    args = ["sbatch","--parsable","--account="+ENV.get("SLURM_ACCOUNT","pi-dfreedman"),
            "--partition=caslake","--qos=caslake","--export=ALL","--chdir="+str(Path.cwd()),
            "--cpus-per-task=1","--time=23:00:00","--mem="+str(mem)+"G","--job-name=sgc_"+stage,
            "--output="+str(folder/"logs"/(stage+"_%A_%a.log"))]
    if deps:
        args.extend(["--dependency="+",".join(deps),"--kill-on-invalid-dep=yes"])
    if array:
        n,limit=array
        args.append(f"--array=1-{n}%{min(n,limit)}")
    child = {k:v for k,v in ENV.items() if not k.startswith(("SLURM_ARRAY_","SBATCH_"))}
    answer = run(*args, LAUNCH,"worker",Path.cwd(),folder,wave,stage,capture=True,env=child)
    matches = re.findall(r"^([0-9]+)(?:;[^\n]*)?$",answer,re.M)
    ensure(matches, "Cannot parse Slurm submission: "+answer)
    job = matches[-1]
    with (folder/"jobs.tsv").open("a",encoding="utf8") as f:
        f.write(f"{wave.name}\t{stage}\t{job}\n")
    print(stage,job,flush=True)
    return job


def complete(folder,t):
    return (folder/"done"/(t+".json")).is_file()


def queue_wave(folder, pending):
    wave = folder/"waves"/uuid.uuid4().hex[:12]
    n = int(ENV["SCALE_BATCH"])
    selected = pending[:n]
    save(wave/"wave.json",dict(traits=selected,next=pending[n:]))
    if not selected:
        enqueue(folder,wave,"report",24)
        return
    print("Next wave",wave.name,", ".join(selected), flush=True)
    nc = len(ENV["GWAS_CHROMS"].split(","))
    prep = enqueue(folder,wave,"prepare",8)
    afterprep = ("afterok:"+prep,)
    setup = prep
    if not ENV["GWAS_LD_BFILE"] and not (folder/"reference.json").exists():
        setup = enqueue(folder,wave,"ld",12,(nc,3),afterprep)
    stats = enqueue(folder,wave,"stats",12,(len(selected),2),afterprep)
    slots = len(selected)*nc*int(ENV["GWAS_SHARDS"])
    fit = enqueue(folder,wave,"fit",40,(slots,int(ENV["GWAS_PARALLEL"])),
                  ("afterok:"+setup,"afterany:"+stats))
    collect = enqueue(folder,wave,"collect",16,deps=("afterok:"+setup,"afterany:"+fit))
    extract = enqueue(folder,wave,"extract",24,(int(ENV["FU_WORKERS"]),int(ENV["FU_PARALLEL"])),
                      ("afterok:"+collect,))
    summary = enqueue(folder,wave,"summarize",40,(2,2),("afterok:"+extract,))
    verify = enqueue(folder,wave,"verify",12,deps=("afterok:"+summary,))
    enqueue(folder,wave,"advance",4,deps=("afterok:"+setup,"afterany:"+":".join(
        [stats,fit,collect,extract,summary,verify])))
    print("Logs in",folder/"logs",flush=True)


def R(script,*args):
    run("Rscript","--vanilla",script,*args)


def pipeline(root,folder,trait,phase):
    path = folder/"traits"/trait
    path.mkdir(parents=True,exist_ok=True)
    run("Rscript","--vanilla",ENGINE/"gwas_pipeline.R",phase,root,path,
        env=dict(ENV, GWAS_TRAITS=trait))
    return path


def monitor_ld(folder,root):
    markers = {}
    for chrom in ENV["GWAS_CHROMS"].split(","):
        prefix = ENV["GWAS_LD_BFILE"].replace("{chr}",chrom) or str(root/"derived/ld"/("chr"+chrom))
        files = [Path(prefix+ext) for ext in (".bed",".fam",".bim")]
        if ENV["GWAS_LD_KEEP"]:
            files.append(Path(ENV["GWAS_LD_KEEP"]))
        for f in files:
            if str(f) not in markers:
                info = f.stat()
                markers[str(f)] = [info.st_size,info.st_mtime_ns]
    dest = folder/"reference.json"
    if dest.exists():
        ensure(read(dest)==markers, "LD inputs changed during execution. Use a new run.")
    else:
        save(dest,markers)


def batch_env(folder,wave):
    batch = read(wave/"batch.json")
    out = folder/"comparisons"/batch["id"]
    ENV.update(FU_GWAS_DIR=str(out), FU_OUT=str(out))
    return batch,out



def collect(folder,wave,traits,root,chroms,shards):
    monitor_ld(folder,root)
    accepted, records, problems = [], [], {}
    for t in traits:
        if not (wave/("stats_"+t)).exists():
            problems[t]="stats"
            continue
        if not all((wave/f"fit_{t}_{c}_{i}").is_file()
                   for c in chroms for i in range(1,shards+1)):
            problems[t]="fit"
            continue
        try:
            dest = pipeline(root,folder,t,"collect")
            if (dest/"zero_components.json").exists():
                save(folder/"done"/(t+".json"),dict(state="zero_gwas_components",wave=wave.name))
                continue
            with (dest/"gwas.csv").open(newline="",encoding="utf8") as f:
                rows = list(csv.DictReader(f))
            ensure(rows and all(r["trait"]==t and r["build"]=="GRCh38" for r in rows), "Invalid GWAS collection")
            records.extend((r["gene"],t,r["format"],r["path"],r["build"]) for r in rows)
            accepted.append(t)
        except (subprocess.CalledProcessError,ValueError,OSError) as exc:
            print("Failed GWAS collection",t,exc,flush=True)
            problems[t]="collect"
    save(wave/"problems.json",problems)
    batch_id = hashlib.sha256(",".join(accepted).encode()).hexdigest()[:20]
    save(wave/"batch.json",dict(id=batch_id,accepted=accepted))
    _,out = batch_env(folder,wave)
    if not accepted:
        print("No GWAS components ready in this wave")
        return
    index = out/"gwas.csv"
    if index.exists():
        with index.open(newline="",encoding="utf8") as f:
            rd = csv.reader(f)
            next(rd)
            ensure(list(map(tuple,rd))==records,"Changed GWAS manifest on restart")
    else:
        table(index,"gene trait format path build",records,",")
    R(ENGINE/"followup.R","coloc","prepare")


def destinations(folder, spec):
    out = {}
    for t in spec["traits"]:
        receipt = folder/"done"/(t+".json")
        if receipt.exists():
            out[t] = read(receipt)
    return out


def receipts(folder,wave,path,traits):
    audit = path/"all_reported/coloc_audit.csv"
    assessed = set()
    if audit.is_file():
        with audit.open(encoding="utf8",newline="") as stream:
            assessed = {r["trait"] for r in csv.DictReader(stream)
                        if r["method"]=="npmle" and r["status"]=="ok" and int(r["n"])>0}
    for t in traits:
        state = "verified" if t in assessed else "no_assessable_pairs"
        save(folder/"done"/(t+".json"),dict(state=state,wave=wave.name,path=str(path)))



def report(folder,wave,spec):
    done = destinations(folder,spec)
    final = len(done)==len(spec["traits"])
    label = "complete" if final else "partial"
    base = Path("enrichment/comparison/expanded_coloc")/spec["panel"]/folder.name/wave.name
    base.mkdir(parents=True,exist_ok=True)
    index = base/"list.tsv"
    targets = [(spec["panel"],t,row["path"]) for t,row in done.items() if row.get("path")]
    table(index,"panel trait path",targets)
    table(base/"status.tsv","panel trait state wave",
          [(spec["panel"],t, done.get(t,{}).get("state","incomplete"),done.get(t,{}).get("wave",""))
           for t in spec["traits"]])
    if targets:
        R(REPORT,index,base/"tables")
        ensure((base/"tables/COMPLETE.txt").exists(),"Report verification failed")
    else:
        print("No verified coloc tables. See trait status and logs.")
    archive = base/("slider_coloc_"+spec["panel"]+"_"+label+".zip")
    with ZipFile(archive.with_suffix(".tmp"),"x",compression=ZIP_DEFLATED) as z:
        z.write(base/"status.tsv","status.tsv")
        if spec["panel"]=="core47":
            z.write(APP/"core47.tsv","core47.tsv")
        if spec["panel"]=="panukb":
            z.write(PANELS.parent/"panukb_207.tsv","panukb_207.tsv")
        if targets:
            for f in (base/"tables").iterdir():
                if f.is_file():
                    z.write(f,"tables/"+f.name)
        for t in done:
            f = folder/"traits"/t/"gwas_counts.csv"
            if f.is_file():
                z.write(f,"gwas_counts/"+t+".csv")
        z.writestr("settings.json",json.dumps({k:spec["settings"][k] for k in SETTINGS
                    if k not in ("GWAS_LD_KEEP","GWAS_LD_BFILE","GWAS_PLINK2")},indent=2))
    with ZipFile(archive.with_suffix(".tmp")) as z:
        ensure(z.testzip() is None,"Corrupt report ZIP")
    archive.with_suffix(".tmp").rename(archive)
    save(folder/"latest_report.json",dict(state=label,traits=len(done),verified_coloc=len(targets),archive=str(archive)))
    print(label,archive,flush=True)
    ensure(final, "Partial report. Inspect failed tasks and run resume for incomplete traits.")



def worker(folder,wave,stage):
    spec = verified_spec(folder)
    root, panel = Path(spec["root"]),spec["panel"]
    slips = read(wave/"wave.json")
    traits = slips["traits"]
    chroms = ENV["GWAS_CHROMS"].split(",")
    shards = int(ENV["GWAS_SHARDS"])
    i = int(ENV.get("SLURM_ARRAY_TASK_ID","1"))-1
    print(panel,wave.name,stage,"task",i+1,traits,flush=True)
    if stage == "prepare":
        verify_files()
        for t in traits:
            pipeline(root,folder,t,"prepare")
        if (folder/"reference.json").exists() or ENV["GWAS_LD_BFILE"]:
            monitor_ld(folder,root)
    elif stage == "ld":
        plink = (folder/"traits"/traits[0]/"plink.path").read_text().strip()
        run(sys.executable,"-u",ENGINE/"prepare_gwas_ld.py","--root",root,"--chrom",chroms[i],"--plink",plink)
    elif stage == "stats":
        t = traits[i]
        run(*stats_command(panel,root,t))
        save(wave/("stats_"+t),dict(ready=sha(root/"derived/gwas"/t/"READY")))
    elif stage == "fit":
        t = traits[i%len(traits)]
        chr_id = chroms[(i//len(traits))%len(chroms)]
        shard = 1+i//(len(traits)*len(chroms))
        stamp = wave/("stats_"+t)
        if not stamp.exists():
            print("Skipping failed statistics preparation",t)
            return
        ensure(read(stamp)["ready"]==sha(root/"derived/gwas"/t/"READY"),"Changed GWAS inputs")
        R(ENGINE/"finemap_gwas.R",root,folder/"traits"/t,t,chr_id,shard,shards)
        save(wave/f"fit_{t}_{chr_id}_{shard}",dict(success=True))
    elif stage == "collect":
        collect(folder,wave,traits,root,chroms,shards)
    elif stage in ("extract","summarize","verify"):
        batch, out = batch_env(folder,wave)
        if not batch["accepted"]:
            return
        R(ENGINE/"followup.R","coloc",stage,i+1,ENV.get("SLURM_ARRAY_TASK_COUNT","1"))
        if stage == "verify":
            path = Path((out/"coloc/latest_verified.txt").read_text().strip())
            ensure(path.parent == out/"coloc" and (path/"run_summary.csv").is_file(),"Unverified coloc path")
            receipts(folder,wave,path,batch["accepted"])
    elif stage == "advance":
        problems = read(wave/"problems.json") if (wave/"problems.json").exists() else {}
        retry = {t:problems.get(t,"collection_or_coloc") for t in traits if not complete(folder,t)}
        save(wave/"incomplete.json",retry)
        print("Incomplete in this wave",retry,flush=True)
        queue_wave(folder,slips["next"])
    elif stage == "report":
        report(folder,wave,spec)
    else:
        raise ValueError("Unknown stage: "+stage)


def jobs(folder):
    path = folder/"jobs.tsv"
    return [r.split("\t") for r in path.read_text().splitlines() if r] if path.exists() else []


def active(folder):
    ids = {x[2] for x in jobs(folder)}
    if not ids:
        return []
    queue = run("squeue","-h","-u",ENV["USER"],"-o","%i %j %T %M %R",capture=True)
    return [r for r in queue.splitlines() if r.split()[0].split("_")[0] in ids]


def status(folder):
    if not (folder/"plan.json").is_file():
        print("No run at",folder)
        return
    spec = read(folder/"plan.json")
    completed = destinations(folder,spec)
    print("Run",folder)
    print(len(completed),"/",len(spec["traits"]),"traits processed,",
          sum("path" in x for x in completed.values()),"with verified coloc outputs")
    print("Outcomes",dict(Counter(x["state"] for x in completed.values())))
    print("Logs",folder/"logs")
    records = jobs(folder)
    if records:
        last = [j for j in records if j[0]==records[-1][0]]
        print("Latest jobs",", ".join(j[1]+" "+j[2] for j in last))
        if shutil.which("squeue"):
            print(*active(folder)[:30],sep="\n")
        if shutil.which("sacct"):
            accounting = subprocess.run(["sacct","-X","-j",",".join(j[2] for j in last),"-n","-P",
                            "--format=JobID,JobName,State,ExitCode"],capture_output=True,text=True)
            counts = Counter()
            for row in accounting.stdout.splitlines():
                fields = row.split("|")
                if len(fields)<4:
                    continue
                job,stage,state,code = fields[:4]
                counts[stage,state]+=1
                if state not in ("COMPLETED","PENDING","RUNNING","COMPLETING") and counts[stage,state]<=3:
                    print("Inspect",job,stage,state,code)
            for (stage,state),n in counts.items():
                print(stage,state,n)
    for file in sorted((folder/"waves").glob("*/incomplete.json")):
        failed = {t:k for t,k in read(file).items() if t not in completed}
        if failed:
            print("Needs resume",file.parent.name,failed)
    if (folder/"latest_report.json").exists():
        print("Last report", read(folder/"latest_report.json"))


def main():
    if sys.argv[1:2] == ["worker"]:
        return worker(Path(sys.argv[2]),Path(sys.argv[3]),sys.argv[4])
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",nargs="?",default="status",
                        choices=["check","list","plan","submit","resume","status","download","report"])
    parser.add_argument("panel",choices=list(DEFAULT),nargs="?",default="core47")
    args = parser.parse_args()
    action,panel = args.action,args.panel
    root,folder = layout(panel)
    if action=="status":
        return status(folder)
    if action=="list":
        return print(*catalog(panel),sep="\n")
    if action in ("resume","report"):
        ensure((folder/"plan.json").exists(),"No matching plan. Check SCALE_RUN and panel.")
        spec = verified_spec(folder)
        if ENV.get("SCALE_RUN") and folder.name != ENV["SCALE_RUN"]:
            raise ValueError("Invalid run")
        ensure(spec["panel"]==panel and spec["root"]==str(root),"Wrong panel or input directory")
        traits = spec["traits"]
    else:
        traits,cfg = selection(panel)
        work_env(cfg,root)
        print("Panel",panel,"traits",len(traits),"batch",cfg["SCALE_BATCH"],
              "methods",cfg["FU_METHODS"],"chromosomes",cfg["GWAS_CHROMS"])
        print("Selection",",".join(traits))
        print("Run",folder)
        if action=="plan":
            return
        if action=="download":
            for t in traits:
                run(*stats_command(panel,root,t),"--download-only")
            if not cfg["GWAS_LD_BFILE"]:
                for c in cfg["GWAS_CHROMS"].split(","):
                    run(sys.executable,ENGINE/"prepare_gwas_ld.py","--root",root,"--chrom",c,"--download-only")
            return
        verify_files()
        spec = identity(panel,root,cfg,traits)
        if action=="check":
            print("Selection, bundled code and scan paths checked. Worker setup checks R and LD.")
            return
    verify_files()
    import fcntl
    folder.mkdir(parents=True,exist_ok=True)
    (folder/"logs").mkdir(exist_ok=True)
    with (folder/".lock").open("ab") as guard:
        fcntl.flock(guard,fcntl.LOCK_EX|fcntl.LOCK_NB)
        ensure(not active(folder),"Jobs are active for this run. Use status.")
        if action=="submit":
            ensure(not (folder/"plan.json").exists(),"Use resume or set a fresh SCALE_RUN")
            save(folder/"plan.json",spec)
        pending = [t for t in traits if not complete(folder,t)]
        if action=="report":
            pending = []
        queue_wave(folder,pending)
        print("Follow with bash job/enrichment/slider_gwas_coloc.sh status",panel)


if __name__=="__main__":
    try:
        main()
    except (ValueError,KeyError,OSError,subprocess.CalledProcessError) as exc:
        sys.exit(str(exc))
