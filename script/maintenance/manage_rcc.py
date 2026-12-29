#!/usr/bin/env python3
"""Build navigation links or a small private snapshot from the existing review.

Commands are independent. No physical relocations or Slurm submissions.
"""
import argparse
import csv
from datetime import datetime, timezone
import hashlib
import io
import os
from pathlib import Path
import re
import stat
import sys
from zipfile import ZipFile
import archive_em
import layout
import organize

ONLINE = layout.ONLINE
SMOOTH = layout.SMOOTH.rsplit("/",1)[0]
L1 = "experiments/slider_l1_initialization/run_susie_2026-11-19"
REVIEW = "inventory/rcc/review.zip"
REQUIRED = ("history.csv","prior_after.csv","manifest.csv","audit.csv","priors.csv")


def rows(z, name):
    with z.open(name + ".csv") as stream:
        yield from csv.DictReader(io.TextIOWrapper(stream,encoding="utf-8-sig",newline=""))


def check_online(root):
    """Name and batch check only. No statistical result is loaded."""
    last = layout.last_completed(root)
    if not last:
        return None, "No completed round in the ledger."
    folder = organize.safe(root,last)
    table = folder/"manifest.csv"
    fitted = folder/"results"
    if not (table.is_file() and fitted.is_dir()) or organize.linked(table) or organize.linked(fitted):
        return None, last+" lacks the fitted tree or its manifest."
    with table.open(encoding="utf-8-sig", newline="") as f:
        ids = [r.get("gene") for r in csv.DictReader(f)]
    with (root/ONLINE/"iteration_summary.csv").open(encoding="utf-8-sig",newline="") as f:
        records = [r for r in csv.DictReader(f) if r["iteration"].isdigit() and
                   int(r["iteration"])==int(last[-3:])]
    if len(records)!=1 or not ids or not all(ids) or len(ids)!=len(set(ids)):
        return None, "Invalid gene manifest or ambiguous ledger row."
    r = records[0]
    if int(r.get("genes") or 0)!=len(ids):
        return None, "Ledger and manifest disagree on number of genes."
    expected = {x+".rds" for x in ids}
    with os.scandir(str(fitted)) as scan:
        observed = {e.name for e in scan if e.name.endswith(".rds") and e.is_file(follow_symlinks=False)}
    if expected!=observed:
        return None, "RDS filenames disagree with manifest ({} missing, {} extra).".format(
            len(expected-observed),len(observed-expected))
    batches=int(r.get("batches") or 0)
    if r.get("method")=="online":
        if not batches or str(batches)!=r.get("updates_completed") or str(batches)!=r.get("updates_planned"):
            return None, "Online batch totals are inconsistent."
        all_genes=[]
        for i in range(1,batches+1):
            b=folder/"batches"/("batch_%02d"%i)
            if not all((b/name).is_file() and (b/name).stat().st_size for name in REQUIRED+("commit.rds",)):
                return None, "Missing batch records at "+str(b)
            with (b/"manifest.csv").open(encoding="utf-8-sig",newline="") as f:
                genes=[x["gene"] for x in csv.DictReader(f)]
            for field,suffix in (("receipts",".json"),("success",".csv")):
                if not (b/field).is_dir() or set(os.listdir(str(b/field)))!={g+suffix for g in genes}:
                    return None, "Incomplete {} at {}".format(field,b)
            all_genes.extend(genes)
        if sorted(all_genes)!=sorted(ids):
            return None, "Batch manifests do not partition the expected gene set."
    return last, "{} has {} matching filenames and {} recorded batches. Check fit audits separately.".format(
        last,len(ids),batches)


def more_views(root, links):
    def add(s,t):
        if (root/s).exists():
            if t in links and links[t]!=s:
                raise ValueError("Conflicting destinations "+t)
            links[t]=s
    # Confirm the round against *this* filesystem. The archived 025 comparison
    # and the partial 026 tree remain labelled with their actual numbers.
    for t in list(links):
        if re.match(r"^(results|summary)/slider_em_last/iteration_\d+$",t):
            del links[t]
    valid, why=check_online(root)
    print("Online EM check:",why)
    if valid:
        add(valid,"results/slider_em_last/"+valid.split("/")[-1])
        add("summary_slider_em/"+valid.split("/")[-1],"summary/slider_em_last/"+valid.split("/")[-1])
    for s,t in (
        (ONLINE+"/iteration_025","archive/em/slider/comparison_025"),
        (ONLINE+"/iteration_026","archive/em/slider/round_026"),
        ("summary_slider_em/prior_sensitivity_001_vs_025","summary/analysis/smooth001_vs_online025"),
        (layout.FIX+"/summaries/prior_sensitivity","summary/analysis/prior_sensitivity"),
        (layout.FIX+"/summaries/slider_selection","summary/analysis/slider_selection"),
        (layout.FIX+"/summaries/slider_case_studies","summary/analysis/slider_cases"),
        ("results_em/iteration_017","archive/em/mix/warm_start_017"),
        (layout.MIX+"/summary","summary/susie_mix/iteration_018_tables"),
        (SMOOTH+"/iteration_000","archive/em/slider/smooth_start_000"),
        (SMOOTH+"/code","script/scan/slider_em/smooth_deployed"),
        (SMOOTH+"/jobs","job/em/smooth_jobs"),
        ("workflows/slider_online_015_025","script/scan/slider_em/online"),
        ("initialization_attempt","archive/em/attempts/initialization_attempt"),
        ("slider_inplace_runtime_2026-10-29","archive/em/attempts/inplace_runtime"),
        (L1+"/bootstrap_slider_discrete_unimodal0","script/scan/slider_npmle_unimodal/bootstrap_deployed"),
        ("summary_slider_em/frozen_cs_refit","summary/analysis/frozen_cs_refit"),
        ("simulation results","simulation/main/n500"),
        ("output/slider_expression_elbo","summary/analysis/expression_elbo"),
        ("output/slider_expression_20bins","summary/analysis/expression_20bins"),
        ("output/slider_elbo_all","summary/analysis/elbo"),
        ("output/slider_stability","summary/analysis/stability"),
        ("output/slider_secondary_refit","summary/analysis/secondary_refit"),
        ("slider_secondary","script/analysis/credible_sets/secondary_deployment"),
        ("delta_mix_snp","script/simulation/small_delta/paired_release"),
        ("enrich_mix18","script/enrichment/mix18_release"),
        ("enrich_mix18/run.sh","job/enrichment/mix18_release.sh"),
        ("enrich_segdup","script/enrichment/segdup_release"),
        ("enrich_segdup/run.sh","job/enrichment/segdup_release.sh"),
        ("delta_mix_snp/run.R","job/simulation/paired_release.R"),
    ):
        if t=="simulation/main/n500" and (root/"simulation_results").is_dir():
            t="simulation/main/rcc_flat"
        if t in links and not (root/links[t]).exists():
            del links[t]
        add(s,t)
    for name in ("small_delta","small_delta_rcc","delta_uniform","delta_zero","delta_paired"):
        add(name,"archive/simulation/releases/"+name)
    for name in ("finish_2026-11-24","finish_v2_2026-11-24","inner100_2026-11-23",
                 "stop001_2026-11-26","continuous_2026-11-20"):
        add(SMOOTH+"/"+name,"job/em/smooth/"+name)
    for name in ("one_cs_dominant","one_cs_recessive","matched_cs_lead_distances",
                 "additive_1cs_vs_mix_2cs","blood_vessel"):
        add("plot/"+name,"plot/analysis/"+name)
    # Root R scripts unique to RCC are retained as separate sources.
    for f in root.glob("*.R"):
        if not f.is_file() or f.name in links.values():
            continue
        if f.name.startswith("generate_sim_figures"):
            dest="script/plot/simulation/rcc"
        elif re.search("plot|tts_|tss_",f.name,re.I):
            dest="script/plot/legacy/rcc"
        elif re.search("npmle|nmple|mixsqp|unimod",f.name,re.I):
            dest="script/scan/slider_npmle_unimodal/rcc_exploratory"
        else:
            dest="script/draft/rcc"
        add(f.name,dest+"/"+f.name)


def snapshot_candidates(root,counts):
    # Whitelist code and run identifiers. Walk only entries listed in the review.
    # No per-gene output, current genotype, installed libraries, or blanket recursion.
    recorded={}
    with ZipFile(str(root/REVIEW)) as z:
        for r in rows(z,"scripts"):
            p=r["path"]
            if not re.search(r"(^|/)(library|r_library|vendor|node_modules|data|logs|tmp|results|genes|\.git)(/|$)",p,re.I):
                recorded[p]="script"
        for r in rows(z,"markers"):
            p=r["path"]
            if p in recorded or "/genes/" in p or "/results/" in p:
                continue
            if (p.split("/")[0] in ("results_em",ONLINE,SMOOTH,"results_slide_prior_informed_em",
                    "workflows","initialization_attempt","slider_inplace_runtime_2026-10-29",
                    "summary_slider_em","experiments",layout.FIX,"script","job") or p.startswith(layout.SD+"/")):
                name=p.split("/")[-1].lower()
                if name in ("tissue_audit.csv","res_cs_summary.csv","complete.rds","component_audit.csv"):
                    continue
                if name in archive_em.RDS or name in ("plan.rds","manifest.rds","state.rds","model.rds") or (
                        re.search(r"\.(csv|txt|json|tsv|md)(\.gz)?$",name) or "sha256" in name):
                    if not any(seg in p.split("/") for seg in ("r_library","library","raw","data","vendor","gwas")):
                        recorded[p]="metadata"
    for n in (17,18):
        folder="results_em/iteration_%03d/completed"%n
        p=organize.safe(root,folder)
        if p.is_dir():
            for f in p.iterdir():
                if re.fullmatch(r"chunk_\d+\.(csv|done)",f.name):
                    recorded[folder+"/"+f.name]="receipt"
    for rel in ("workflows/slider_online_015_025","workflows/slider_prior_informed_em",
                "results_slide_prior_em","results_em",SMOOTH,layout.FIX+"/current"):
        for name in ("state.rds","model.rds","stages.csv","CACHE_ROOT","prior_history_long.csv",
                     "manifest.csv","last_array_job_id.txt","last_continuation_job_id.txt"):
            if (root/rel/name).is_file(): recorded[rel+"/"+name]="metadata"
    # Include the 025/026 batch commits alongside their small text histories.
    for n in (25,26):
        for b in range(1,62):
            folder=ONLINE+"/iteration_%03d/batches/batch_%02d"%(n,b)
            for name in ("input.rds","commit.rds","running_counts_per_gene.rds"):
                p=folder+"/"+name
                if (root/p).is_file(): recorded[p]="batch"
    for p,kind in sorted(recorded.items()):
        if archive_em.PRIVATE.search(p):
            continue
        try:
            item=organize.safe(root,p)
            info=item.lstat()
        except FileNotFoundError:
            counts["missing"]+=1
            print("Missing indexed path",p,file=sys.stderr)
            continue
        if stat.S_ISREG(info.st_mode):
            yield p,kind,info


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("action",choices=("plan","apply","snapshot"))
    ap.add_argument("--root",type=Path,default=Path("."))
    a=ap.parse_args()
    root=a.root.resolve(strict=True)
    os.umask(0o077)
    review=organize.safe(root,REVIEW)
    with ZipFile(str(review)) as z:
        if next(rows(z,"errors"),None):
            raise ValueError("Resolve the reported inventory errors first.")
        print("Using",review,"with",sum(1 for r in rows(z,"scripts")),"indexed scripts")
    if a.action=="snapshot":
        dest=organize.safe(root,"archive/em/rcc_metadata_"+datetime.now(timezone.utc).strftime("%Y%m%d_%H%M%S_%f")+".zip")
        counts=archive_em.archive(root,dest,256*1024**2,select=snapshot_candidates)
        with ZipFile(str(dest)) as z:
            for r in rows(z,"manifest"):
                digest=hashlib.sha256()
                with z.open("files/"+r["original_path"]) as f:
                    for chunk in iter(lambda:f.read(1024*1024),b""): digest.update(chunk)
                if digest.hexdigest()!=r["sha256"]:
                    raise ValueError("Snapshot verification failed")
        print("Verified",dest,dict(counts))
        return 2 if counts["missing"] or counts["changed_during_read"] else 0
    folder="inventory/layout_"+datetime.now(timezone.utc).strftime("%Y%m%d_%H%M%S_%f")
    actions=organize.execute(root,apply=a.action=="apply",out=folder,navigation=more_views)
    if a.action=="apply":
        index=organize.safe(root,"results/susie_1_0/baseline.csv",leaf=True)
        if not organize.present(index):
            organize.view(root/folder/"baseline.csv",index)
        print("Baseline index",index)
    return 2 if any(r[3] in ("conflict","linked_parent") for r in actions) else 0

if __name__=="__main__":
    sys.exit(main())
