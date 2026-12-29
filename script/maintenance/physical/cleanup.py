#!/usr/bin/env python3
"""Run at the RCC project root. See README.md. No jobs submitted."""
import argparse
import datetime
import getpass
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from contextlib import contextmanager

from planning import (views, prepare_moves, classify, save_map, checkpoint,
                      guard_files, CODE)
from transaction import (checked, digest, require, present, write_json, read_json,
                         read_table, validate, forward, reverse, rename_exclusive)

HOME = "inventory/physical"
CMD = "python3 -B "+CODE+"cleanup.py "


def idle(root):
    # Never assume that a failed or unavailable scheduler means an empty queue.
    r = subprocess.run(["squeue","-h","-u",getpass.getuser(),"-o","%i|%Z|%o|%j"],
                       stdout=subprocess.PIPE,stderr=subprocess.PIPE,
                       universal_newlines=True,timeout=90,check=True)
    for row in r.stdout.splitlines():
        if not row.strip():
            continue
        fields = row.split("|")
        require(len(fields)>=4,"Cannot interpret squeue. No changes.")
        work = fields[1]
        project = (root.name in row or not work.startswith("/") or
                   fields[-1].startswith(("mx18","sdp_","sdu_","slider","slide_","susie")))
        require(not project,"Project or ambiguous Slurm job "+fields[0]+" is active. Wait for it to finish.")


@contextmanager
def locked(root):
    import fcntl
    p = checked(root,HOME+"/lock",True)
    fd = os.open(str(p),os.O_CREAT|os.O_RDWR|os.O_NOFOLLOW,0o600)
    try:
        fcntl.flock(fd,fcntl.LOCK_EX|fcntl.LOCK_NB)
        yield
    finally:
        os.close(fd)


def stamp():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%d_%H%M%S_%f")


def load(root, info):
    p = checked(root,HOME+"/"+info["id"]+"/plan.json")
    plan = read_json(p)
    require(digest(p)==info["sha"] and str(root)==plan["root"] and plan["stage"]==info["stage"],
            "Preview identity mismatch. Keep manifests and state intact.")
    return p.parent,plan


def mapping(plan):
    return {m["src"]:m["dst"] for m in plan["moves"]}


def sha_bundle(root):
    for line in (root/CODE/"SHA256SUMS").read_text(encoding="utf-8").splitlines():
        h,name = line.split("  ",1)
        p = checked(root,name)
        require(name.startswith(CODE) and not p.is_symlink() and digest(p)==h,
                "Incorrect cleanup release "+name)


def review(root, state, stage, logs):
    prev = state["stack"]
    require(not prev or (stage=="park" and prev[-1]["stage"]=="clean"),
            "A cleanup is already active. Use status or restore it before a new plan.")
    folder = root/HOME/stamp()
    folder.mkdir()
    if sys.platform.startswith("linux"):
        smoke_test(folder,stage=="park")
    print("Reading the script inventory and live code. No fit tree traversal.",flush=True)
    checks = checkpoint(root,{})
    chosen, hashes, counts = classify(root,folder,stage,logs)
    moves, links = prepare_moves(root,chosen,views(root))
    save_map(root,folder,moves,links,stage,checks,counts)
    require(moves,"No eligible moves. See decisions.csv.")
    plan = dict(root=str(root),stage=stage,moves=moves,links=links,checks=checks,
                logs=logs,hashes=hashes)
    write_json(folder/"plan.json",plan)
    state["preview"] = dict(id=folder.name,stage=stage,sha=digest(folder/"plan.json"))
    print("Only a preview. Read decisions.csv and moves.csv.")
    if stage=="park":
        print("Idle storage only. Restore original deployment paths with work before any jobs.")
    print("To proceed:",CMD+("park" if stage=="park" else "apply")+" "+folder.name+
          (" --check-studies" if stage=="clean" else ""))


def test_rename(folder):
    with tempfile.TemporaryDirectory(dir=str(folder)) as tmp:
        x,y = Path(tmp)/"x",Path(tmp)/"y"
        x.mkdir()
        rename_exclusive(x,y)
        rename_exclusive(y,x)


def smoke_test(folder,park):
    """Prove an actual round trip on the project filesystem using tiny fixtures."""
    with tempfile.TemporaryDirectory(dir=str(folder)) as tmp:
        base = Path(tmp)
        (base/"script").mkdir()
        (base/"fixture.R").write_bytes(b"example")
        os.symlink("../fixture.R",str(base/"script/fixture.R"))
        mapping = {"fixture.R":"script/fixture.R"}
        known = {"script/fixture.R":"fixture.R"}
        if park:
            (base/"fits").mkdir()
            (base/"fits/gene").write_bytes(b"unchanged")
            os.symlink("../fits/gene",str(base/"script/gene"))
            mapping["fits"]="archive/old"
            known["script/gene"]="fits/gene"
        moves,links = prepare_moves(base,mapping,known)
        plan = {"moves":moves,"links":links}
        forward(base,plan,base)
        reverse(base,plan,base)
        require((base/"script/fixture.R").read_bytes()==b"example","Filesystem trial failed")
    print("Disposable filesystem trial passed.",flush=True)


def verify(root,plan):
    validate(root,plan,True)
    changed = mapping(plan)
    guard_files(root,changed,plan["hashes"])
    require(checkpoint(root,changed)==plan["checks"],"Deployment checks changed.")
    print("Verified",len(changed),"moves,",len(plan["hashes"]),"script hashes and deployment checks.")


def check_studies(root):
    print("Checking simulation and four-model enrichment. No submissions.",flush=True)
    subprocess.run(["bash","rcc_segdup/studies.sh","preflight"],cwd=str(root),check=True)


def apply(root,state,statefile,stage,token,studies=False):
    info = state.get("preview")
    require(info and info["id"]==token and info["stage"]==stage,
            "Use the exact apply or park command printed by the latest matching plan.")
    folder,plan = load(root,info)
    idle(root)
    validate(root,plan,False)
    require(checkpoint(root,{})==plan["checks"],"Inputs changed since preview. Make another plan.")
    if studies:
        check_studies(root)
    print("Rechecking source files and script references...",flush=True)
    again,hashes,_ = classify(root,folder/("check_"+stamp()),stage,plan["logs"])
    require(again==mapping(plan) and hashes==plan["hashes"],
            "Sources or dependency checks changed. Make another plan.")
    moves,links = prepare_moves(root,again,views(root))
    require(moves==plan["moves"] and links==plan["links"],"Files or links changed since preview.")
    if stage=="park":
        test_rename(folder)
    if sys.platform.startswith("linux"):
        smoke_test(folder,stage=="park")
    # Keep this backup on RCC. No genotype, expression or gene-fit files.
    if stage=="clean":
        from zipfile import ZipFile, ZIP_DEFLATED
        with ZipFile(str(folder/"loose_sources.zip"),"x",ZIP_DEFLATED) as z:
            for name in again:
                if name.lower().endswith(".r"):
                    z.write(str(root/name),name)
        with ZipFile(str(folder/"loose_sources.zip")) as z:
            require(z.testzip() is None,"Could not verify script backup.")
    idle(root)
    state["pending"] = info
    state["preview"] = None
    write_json(statefile,state)
    try:
        forward(root,plan,folder)
        verify(root,plan)
        if studies:
            check_studies(root)
    except BaseException:
        print("Stopped. Restoring original locations.",file=sys.stderr)
        reverse(root,plan,folder)
        state["pending"]=None
        write_json(statefile,state)
        raise
    state["pending"] = None
    state["stack"].append(info)
    write_json(statefile,state)
    print("Completed",stage,"under",folder)
    if stage=="park":
        print("PARKED. Before any analysis:",CMD+"work")
    else:
        print("Ready for the original launchers. Check both studies with bash rcc_segdup/studies.sh preflight")


def restore(root,state,statefile,action):
    pending = state.get("pending")
    if pending:
        require(action=="recover","An interruption is recorded. Use recover.")
        info = pending
    else:
        require(action!="recover","No interrupted operation.")
        if not state["stack"]:
            print("No physical moves to undo.")
            return
        info = state["stack"][-1]
        if action=="work" and info["stage"]!="park":
            print("Working layout already active.")
            return
    folder,plan = load(root,info)
    idle(root)
    if not pending:
        validate(root,plan,True)
        state["pending"]=info
        state["preview"]=None
        write_json(statefile,state)
    reverse(root,plan,folder)
    if state["stack"] and state["stack"][-1]==info:
        state["stack"].pop()
    state["pending"]=None
    write_json(statefile,state)
    print("Restored original names and navigation for",info["id"],info["stage"])
    if state["stack"]:
        print("The earlier cleanup remains. Use undo again only if its original loose paths are needed.")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("action",choices=("plan","apply","verify","status","undo","recover",
                                      "plan-park","park","work","where"))
    ap.add_argument("argument",nargs="?",help="plan ID for apply/park, old path for where")
    ap.add_argument("--logs",action="store_true",help="also file recognized historical job logs")
    ap.add_argument("--check-studies",action="store_true",help="run both verified RCC preflights before and after a normal apply")
    args = ap.parse_args()
    require(not args.logs or args.action=="plan","--logs is a normal plan option only.")
    require(not args.check_studies or args.action=="apply","Use --check-studies with apply only.")
    require(sys.platform.startswith("linux"),"Use this release only on Linux RCC.")
    os.umask(0o077)
    root = Path.cwd().resolve(strict=True)
    require(Path(__file__).resolve()==checked(root,CODE+"cleanup.py") and
            checked(root,"inventory/rcc/review.zip").is_file(),
            "Run in the existing susie_mix root with the RCC review.")
    sha_bundle(root)
    with locked(root):
        statefile = checked(root,HOME+"/state.json")
        state = read_json(statefile) if present(statefile) else dict(stack=[],preview=None,pending=None)
        action = args.action
        if action=="status":
            for what in ("stack","preview","pending"):
                print(what,state[what])
            return
        if action=="recover":
            return restore(root,state,statefile,action)
        require(not state["pending"],"Interrupted operation. Run "+CMD+"recover before continuing.")
        if action in ("plan","plan-park"):
            state["preview"]=None
            write_json(statefile,state)
            review(root,state,"park" if action=="plan-park" else "clean",args.logs)
            write_json(statefile,state)
        elif action in ("apply","park"):
            apply(root,state,statefile,"park" if action=="park" else "clean",args.argument,args.check_studies)
        elif action in ("undo","work"):
            restore(root,state,statefile,action)
        elif action=="where":
            from references import _translate
            require(args.argument,"Provide a project-relative path.")
            name = args.argument
            for info in state["stack"]:
                name = _translate(name,mapping(load(root,info)[1]))
            print(checked(root,name))
        else:
            if not state["stack"]:
                print("No moves applied.",checkpoint(root,{}))
            else:
                verify(root,load(root,state["stack"][-1])[1])
                if state["stack"][-1]["stage"]=="park":
                    print("PARKED. Before any analysis:",CMD+"work")


if __name__=="__main__":
    try:
        main()
    except (OSError,ValueError,subprocess.SubprocessError) as exc:
        sys.exit("Stopped: "+str(exc)+"\nInspect "+CMD+"status before running jobs.")
