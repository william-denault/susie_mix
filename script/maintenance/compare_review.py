#!/usr/bin/env python3
"""Compare a synced RCC inventory with source files on the laptop. No extraction."""
import argparse
from collections import Counter
import csv
import hashlib
from pathlib import Path
import re
from zipfile import ZipFile
import layout
from manage_rcc import rows, REVIEW, ONLINE, SMOOTH, REQUIRED

def write(file, table):
    with file.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(table[0]))
        w.writeheader()
        w.writerows(table)

def shallow(path):
    return path.count("/")<=2 or path.endswith(("/results","/summary"))

def summary(root, destination):
    root=root.resolve()
    destination.mkdir(exist_ok=False,parents=True)
    with Path(__file__).with_name("moves.csv").open(encoding="utf-8",newline="") as f:
        moves={r["source"]:r["target"] for r in csv.DictReader(f)}
    with ZipFile(str(root/REVIEW)) as z:
        if z.testzip() is not None or next(rows(z,"errors"),None):
            raise ValueError("Corrupt or incomplete review")
        d={r["path"]:r for r in rows(z,"directories") if shallow(r["path"])}
        markers={r["path"] for r in rows(z,"markers")}
        scripts=list(rows(z,"scripts"))
        review=z.read("README.md").decode().splitlines()[2]
    def n(p,k="files"):
        return int(d.get(p,{}).get(k,0))
    top=sorted((p for p in d if "/" not in p and p!="."),key=lambda p:-n(p,"bytes"))
    write(destination/"storage.csv",[d[p] for p in top])
    def action(p):
        if p.startswith("job/"): return "Retain original launcher and environment"
        if "/" not in p: return "Review as an RCC source or draft"
        if p.startswith("script/"): return "Compare version before any sync"
        return "Preserve deployment path"
    all_scripts=[]
    core=[]
    for r in sorted(scripts,key=lambda r:r["path"]):
        name=r["path"]
        local=moves.get(name,name)
        p=root/local
        state="no_local_counterpart"
        h=""
        if not p.is_absolute() or ".." in Path(local).parts or Path(local).drive or Path(local).is_absolute():
            raise ValueError("Invalid review path")
        if p.is_file() and r["sha256"]:
            raw=p.read_bytes()
            h=hashlib.sha256(raw).hexdigest()
            if h==r["sha256"]: state="identical"
            else:
                lf=raw.replace(b"\r\n",b"\n")
                state="line_endings" if any(hashlib.sha256(b).hexdigest()==r["sha256"]
                        for b in (lf,lf.replace(b"\n",b"\r\n"))) else "different"
        elif p.is_file(): state="unhashed"
        record=dict(rcc=name,local=local,comparison=state,role=r["role"],rcc_sha256=r["sha256"],
                    local_sha256=h,decision=action(name))
        all_scripts.append(record)
        if "/" not in name or name.startswith(("job/","script/")):
            core.append(record)
    write(destination/"script_inventory.csv",all_scripts)
    important=[x for x in core if x["comparison"]!="identical"]
    if important:
        write(destination/"version_review.csv",important)
    rounds=[]
    for i in range(27):
        base=ONLINE+"/iteration_%03d"%i
        if base not in d: continue
        batches=Counter(p.rsplit("/",1)[0] for p in markers
                        if p.startswith(base+"/batches/batch_") and p.rsplit("/",1)[1] in REQUIRED)
        rounds.append(dict(round=i,files=n(base),logical_bytes=n(base,"bytes"),
            result_entries=n(base+"/results"),batch_dirs_with_markers=len(batches),
            batches_with_five_records=sum(v==5 for v in batches.values()),
            suggested_role="historical" if i<25 else ("verify as final" if i==25 else "partial")))
    write(destination/"online_rounds.csv",rounds)
    old=[x for x in rounds if x["round"]<25]
    count=sum(x["files"] for x in old)
    size=sum(x["logical_bytes"] for x in old)
    stats=Counter(x["comparison"] for x in core)
    lines=["# RCC project assessment","",review,"",
        "The reviewed project contains **{:,} files** ({:.2f} TiB logical), {:,} script candidates and {:,} scheduler jobs. The inventory recorded zero access errors.".format(
        n("."),n(".","bytes")/2**40,len(scripts),n(".","jobs")),"",
        "## Start with the storage and reproducibility risks","",
        "1. Preserve the original fit trees, package environments, chromosome caches and warm starts. New navigation links are inexpensive and can be built before refitting.",
        "2. Online Slider rounds 000–024 account for **{:,} files ({:.1f}% of the tree)** and {:.2f} GiB logical. Archive privately by round to simplify review. File counts and disk usage will only decrease if originals are later retired. The supplied tools leave them in place.".format(
        count,100*count/n("."),size/2**30),
        "3. The inventory found {:,} result entries in 025 versus {:,} in 026. Verify the ledger, batch commits and receipt names before selecting 025. Keep the incomplete 026 for the timing history.".format(
        n(ONLINE+"/iteration_025/results"),n(ONLINE+"/iteration_026/results")),
        "4. Preserve MIX 017 alongside 018. Keep smooth 000 as the starting state for 001. Keep the fixed-prior source runs, the prior-learning cache and the deployed R libraries.",
        "5. Compare the cluster-specific scripts before merging. Preserve original filenames for job launchers. Treat deployments as separate code versions.","",
        "## Scripts and launchers","",
        "Of {:,} script candidates directly in the root or under script/ and job/, {:,} match the local file byte for byte after accounting for reviewed moves, {} differ, {} differ only by line endings and {} have no file at the mapped local path.".format(
        len(core),stats["identical"],stats["different"],stats["line_endings"],stats["no_local_counterpart"]),"",
        "[Version exceptions](version_review.csv) includes the RCC paths and hashes. A missing counterpart can still exist at another location or under a different filename. The [full catalogue](script_inventory.csv) includes generated jobs and installed sources.","",
        "## Largest trees","", "| Directory | Files | Logical GiB |","|---|---:|---:|"]
    lines.extend("| "+p+" | {:,} | {:,.2f} |".format(n(p),n(p,"bytes")/2**30) for p in top[:11])
    lines.extend(["","[Full top-level census](storage.csv) · [Online round breakdown](online_rounds.csv)","",
        "Logical bytes count names and can differ from allocated quota. This review contains file statistics and hashes. It cannot validate fit contents, infer completion solely from filenames, or establish permission to remove data."])
    (destination/"README.md").write_text("\n".join(lines)+"\n",encoding="utf-8")
    print(destination,stats)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,default=Path("."))
    parser.add_argument("--out",type=Path,default=Path("inventory/rcc_assessment"))
    args=parser.parse_args()
    summary(args.root,args.out)
