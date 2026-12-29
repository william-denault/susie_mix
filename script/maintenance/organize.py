#!/usr/bin/env python3
"""Preview or build project navigation and relocate only reviewed, matching files.

Run from the original project root. No fit tree is renamed. Default is preview.
Use --apply for project-local views and --apply --move-reviewed for the file moves.
The generated layout.csv records every decision, including unavailable inputs.
"""
import argparse
import csv
import datetime
import hashlib
import os
import stat
import sys
from collections import Counter
from pathlib import Path

from layout import FOLDERS, paths, last_completed
from legacy import pinned


def present(p):
    return os.path.lexists(str(p))


def linked(p):
    info = p.lstat()
    return stat.S_ISLNK(info.st_mode) or bool(getattr(info,"st_file_attributes",0) & 0x400)


def safe(root, name, leaf=False):
    # No implicit writes via project symlinks, junctions, absolute paths or '..'.
    p = Path(name)
    if p.drive or p.root or not p.parts or ".." in p.parts or p.parts[0].lower() in (".git",".codex",".aws"):
        raise ValueError("Invalid project path "+name)
    here = root
    for part in p.parts[:-1] if leaf else p.parts:
        here = here/part
        if present(here) and linked(here):
            raise ValueError("Existing link in path "+str(here))
    return root/p


def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for block in iter(lambda:f.read(1024*1024),b""):
            h.update(block)
    return h.hexdigest()


def view(src,dst):
    if os.name != "nt":
        os.symlink(os.path.relpath(str(src),str(dst.parent)),str(dst))
    elif src.is_dir():
        import _winapi
        _winapi.CreateJunction(str(src),str(dst))
    else:
        os.link(str(src),str(dst))


def execute(root, apply=False, move=False, restore=False, out=None, navigation=None):
    root = Path(root).resolve(strict=True)
    if not any((root/x).is_dir() for x in ("script/scan_tissue_attempt","slider_fit_npmle_unimod",
                                           "results_em","script/analysis")):
        raise ValueError("Run at the susie_mix project root.")
    with Path(__file__).with_name("moves.csv").open(encoding="utf-8",newline="") as f:
        rows = list(csv.DictReader(f))
    moves = {r["source"]:r["target"] for r in rows}
    if len(moves)!=len(rows) or len(set(moves.values()))!=len(rows):
        raise ValueError("Duplicate entry in moves.csv")
    # In addition to the reviewed hash list, check references unique to this checkout.
    if navigation is not None and (move or restore):
        raise ValueError("Navigation mode cannot relocate files")
    guarded = pinned(root) if move and any((root/s).is_file() for s in moves if s.endswith(".R")) else set()
    actions = []
    def add(kind,src,dst,state,digest=""):
        actions.append([kind,src,dst,state,digest])
    for row in rows:
        s,t,h = row["source"],row["target"],row["sha256"]
        if navigation is not None:
            continue
        if restore: s,t=t,s
        a,b = safe(root,s),safe(root,t)
        if not present(a):
            state = ("already" if sha(b)==h else "relocated_edited") if b.is_file() else "absent"
        elif present(b):
            state = "conflict"
        elif not a.is_file() or sha(a)!=h:
            state = "different"
        elif not restore and s in guarded:
            state = "referenced"
        else:
            state = "move" if move or restore else "available"
        add("restore" if restore else "file",s,t,state,h)
    if not restore:
        links=paths(root,moves)
        if navigation is not None:
            for s,t in moves.items():
                if (root/s).is_file() and s.endswith((".R",".sh")):
                    links[t] = s
            navigation(root, links)
        for t in sorted(set(FOLDERS)):
            p=safe(root,t,leaf=True)
            add("folder","",t,"mkdir" if not present(p) else
                "already" if p.is_dir() and not linked(p) else "conflict")
        for t,s in sorted(links.items()):
            try:
                a,b=safe(root,s),safe(root,t,leaf=True)
            except ValueError:
                add("view",s,t,"linked_parent")
                continue
            if a in b.parents or b in a.parents or a==b:
                raise ValueError("Recursive view "+t)
            if not present(a):
                state="absent" if not present(b) else "conflict"
            elif present(b):
                state="already" if b.exists() and a.samefile(b) else "conflict"
            elif a.is_dir() or a.is_file():
                state="link"
            else:
                state="special"
            add("view",s,t,state)
    report=None
    if out or apply:
        report=safe(root,out or ("inventory/layout_"+datetime.datetime.utcnow().strftime("%Y%m%d_%H%M%S_%f")))
        report.mkdir(parents=True,exist_ok=False)
        with (report/"layout.csv").open("x",encoding="utf-8",newline="") as f:
            w=csv.writer(f)
            w.writerow(["type","original","organized","decision","reviewed_sha256"])
            w.writerows(actions)
        base = root/"results"
        with (report/"baseline.csv").open("x",encoding="utf-8",newline="") as f:
            w=csv.writer(f)
            w.writerow(["gene","baseline_path","bytes"])
            if base.is_dir() and not linked(base) and navigation is None:
                for p in sorted(base.glob("*.rds")):
                    if not linked(p) and p.is_file(): w.writerow([p.stem,"results/"+p.name,p.stat().st_size])
            elif base.is_dir() and not linked(base):
                # Read the flat baseline directory once without stat() of every file.
                with os.scandir(str(base)) as scan:
                    for name in sorted(e.name for e in scan if e.name.endswith(".rds") and e.is_file(follow_symlinks=False)):
                        w.writerow([name[:-4],"results/"+name,""])
        print("Report", report)
    counts=Counter(row[3] for row in actions)
    print("Plan",dict(counts))
    print("Last completed Slider EM according to local history",last_completed(root) or "unknown")
    for kind,s,t,state,h in actions:
        if state in ("conflict","different","referenced","linked_parent","relocated_edited"):
            print(state,s,"->",t)
    if not apply: return actions
    if counts["conflict"]:
        raise ValueError("Resolve conflicting destinations before applying. No project paths changed.")
    with (report/"applied.csv").open("x",encoding="utf-8",newline="") as f:
        w=csv.writer(f)
        w.writerow(["action","source","target","sha256"])
        # Build links before any moves. Never follow links to make a change.
        for op in ("mkdir","link","move"):
            for kind,s,t,state,h in actions:
                if state!=op: continue
                b=safe(root,t)
                a=safe(root,s) if s else None
                if op=="mkdir":
                    b.mkdir(exist_ok=True,parents=True)
                else:
                    b.parent.mkdir(parents=True,exist_ok=True)
                    if present(b): raise FileExistsError(str(b))
                    if op=="link":
                        view(a,b)
                        if not a.samefile(b): raise ValueError("Wrong view "+t)
                    else:
                        if sha(a)!=h: raise ValueError("Source changed "+s)
                        # No clobber. Both endpoints are regular files on the same volume.
                        if os.name=="nt":
                            os.rename(str(a),str(b))
                        else:
                            os.link(str(a),str(b),follow_symlinks=False)
                            if not a.samefile(b) or sha(b)!=h: raise ValueError("Copy verification failed "+t)
                            a.unlink()
                        if sha(b)!=h: raise ValueError("Move verification failed "+t)
                w.writerow([op,s,t,h])
                f.flush()
    print("Applied. Original fit locations and scheduler paths preserved.")
    return actions


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",default=".")
    ap.add_argument("--out",help="New project-relative folder for the plan and baseline index")
    ap.add_argument("--apply",action="store_true",help="Build the views. Default only prints the plan.")
    g=ap.add_mutually_exclusive_group()
    g.add_argument("--move-reviewed",action="store_true",help="Include exact, unreferenced entries in moves.csv")
    g.add_argument("--restore-reviewed",action="store_true",help="Return unchanged reviewed files to original names")
    args=ap.parse_args()
    try:
        execute(args.root,args.apply,args.move_reviewed,args.restore_reviewed,args.out)
    except (OSError,ValueError) as e:
        print("Stopped.",e,file=sys.stderr)
        return 1
    return 0

if __name__=="__main__":
    sys.exit(main())
