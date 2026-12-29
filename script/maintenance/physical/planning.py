"""Classify candidates and validate the previously installed RCC navigation."""
import os
import posixpath
import re
import stat
import zipfile

from references import audit, _translate
from routes import routes, job_log_routes, script_routes
from transaction import (checked, tag, digest, require, read_link, read_table,
                         present, table)

CODE = "script/maintenance/physical/"
MIX_GENES = 18468
EXTRAS = {"script/enrichment/segdup_release":"enrich_segdup",
          "job/enrichment/segdup_release.sh":"enrich_segdup/run.sh"}
# The original RCC inventory classifies these loose scripts as fitting or EM
# routines. Preserve their invocation paths even without a visible caller.
FITTING = {"boostrap_NMPLE_unimod_fitting.R", "unimod_no_unif_mixsqp_fit_L1.R",
           "minibatch_em progression_estiamtion_and 20percent_unif.R", "run_mixsqp_L1.R"}


def views(root):
    """The project inventory found zero links before the navigation step."""
    files = sorted((root/"inventory").glob("layout_*/applied.csv"))
    require(files,"Need the original inventory/layout_*/applied.csv from the navigation step.")
    known = {}
    for file in files:
        for r in read_table(checked(root,file.relative_to(root).as_posix())):
            if r["action"]=="link":
                known[r["target"]]=r["source"]
    for dst,src in EXTRAS.items():
        if checked(root,dst).is_symlink():
            known[dst]=src
    require(known,"No prior navigation links recorded.")
    return known


def prepare_moves(root, mapping, known):
    """Retarget navigation links, including those to children of a whole tree."""
    dev = root.stat().st_dev
    require(len(mapping)==len(set(mapping.values())), "Two sources share a target")
    links = {}
    for name,source in known.items():
        new = _translate(source,mapping)
        if source==new:
            continue
        p = checked(root,name)
        before = posixpath.relpath(source,posixpath.dirname(name))
        require(read_link(p)==before and p.exists(), "Changed or missing old view "+name)
        after = None if name==new else posixpath.relpath(new,posixpath.dirname(name))
        links[name]=dict(before=before,after=after,id=tag(p))
    moves = []
    for a,b in sorted(mapping.items()):
        src,dst = checked(root,a),checked(root,b)
        require(src!=dst and not src.is_symlink(),"Invalid move "+a)
        require(not any(b.startswith(k+"/") or b==k for k in mapping),
                "Nested move "+b)
        ident = tag(src)
        require(stat.S_ISDIR(ident[2]) or stat.S_ISREG(ident[2]),"Invalid type "+a)
        if present(dst):
            require(b in links and links[b]["after"] is None and known.get(b)==a and
                    dst.samefile(src), "Occupied or unrecognized target "+b)
        parent = dst.parent
        while not parent.exists():
            parent = parent.parent
        require(parent.stat().st_dev==ident[0]==dev,"Cross-filesystem move refused "+a)
        require(os.access(str(parent),os.W_OK) and os.access(str(src.parent),os.W_OK),
                "No write access to a parent for "+a)
        moves.append(dict(src=a,dst=b,id=ident,stamp=src.lstat().st_mtime_ns))
    return moves,links


def classify(root,folder,stage,logs):
    mapping = routes(root)
    log_files = job_log_routes(root) if logs else {}
    hints = dict(mapping)
    hints.update(log_files)
    # Explicitly inventory the flat helper/launcher paths without relocating them.
    stable = script_routes(root)
    hints.update((p,p) for p in stable)
    counts = audit(root,hints,folder)
    require(counts["indexed"]>0 and not counts["errors"],
            "Missing inventory or unreadable script. Inspect path_scripts.csv.")
    scripts = {r["script"]:r for r in read_table(folder/"path_scripts.csv")}
    refs = {}
    locations = set()
    for r in read_table(folder/"path_references.csv"):
        script = r["script"]
        if script.startswith(("script/maintenance/","rcc_layout/","rcc_segdup/")):
            continue  # housekeeping code describes the move list
        if r["kind"]=="dynamic" and r["marker"]=="script_location":
            locations.add(script)
        if r["original"]:
            refs.setdefault(r["original"],set()).add(script)
    chosen = {}
    decisions = []
    for a,b in mapping.items():
        p = root/a
        reason = ""
        if p.is_dir():
            reason = "preserve deployment and input paths"
        elif a.lower().endswith(".r"):
            hit = scripts.get(a)
            if not hit or not int(hit["indexed"]) or hit["status"]!="scanned" or int(hit["changed"]):
                reason = "unverified or changed script"
            elif a in FITTING:
                reason = "model fitting or EM routine"
            elif a in locations or int(hit["job"]):
                reason = "script locates itself or is a job"
            elif counts["missing"] or counts["skipped"]:
                reason = "incomplete inventory coverage"
        elif not a.lower().endswith((".zip",".log",".pdf")):
            reason = "keep generated outputs, manifests and historical instructions together"
        if a in refs:
            reason = "referenced by "+str(len(refs[a]))+" scripts"
        move = not reason or stage=="park"
        if move:
            chosen[a]=b
        decisions.append((a,b,"move" if move else "protect",reason))
    for a,b in log_files.items():
        if a in refs:
            decisions.append((a,b,"protect","referenced scheduler log"))
        else:
            decisions.append((a,b,"move","historical scheduler log"))
            chosen[a]=b
    for a,b in sorted(stable.items()):
        decisions.append((a,b,"protect","existing analysis helper or launcher"))
    table(folder/"decisions.csv",["original","organized","decision","risk"],decisions)
    # Include the code inventory in the plan, including newly installed scripts.
    source_hashes = {v["current"]:v["sha256"] for v in scripts.values()
                     if v["status"]=="scanned" and v["sha256"]}
    return chosen,source_hashes,counts


def guard_files(root, mapping, hashes):
    """Verify byte identities, including the unmodified active workhorses."""
    for filename,expected in hashes.items():
        p = checked(root,_translate(filename,mapping))
        require(present(p) and stat.S_ISREG(p.lstat().st_mode) and digest(p)==expected,
                "Code missing or changed since preview: "+filename)


def checkpoint(root, mapping):
    """Check deployment identity using existing manifests, never open a gene RDS."""
    def path(name):
        return checked(root,_translate(name,mapping))
    z = {}
    for f in ("rcc_segdup/SHA256SUMS","enrich_segdup/SHA256SUMS"):
        manifest = path(f)
        for line in manifest.read_text(encoding="utf-8").splitlines():
            h,filename = line.split("  ",1)
            item = path(filename)
            require(not item.is_symlink() and digest(item)==h,"Release hash mismatch "+filename)
        z[f]=digest(manifest)
    for name in ("slider_fit_npmle_unimod/current/manifest.rds",
                 "slider_fit_npmle_unimod/current/SCAN_COMPLETE.rds",
                 "results_slide_prior_em/iteration_summary.csv",
                 "results_em/iteration_018/manifest.csv",
                 "output/slider_small_delta/uniform_full/plan.rds",
                 "output/slider_small_delta/previous_full/plan.rds"):
        p = path(name)
        require(p.is_file() and not p.is_symlink(),"Missing input "+name)
        z[name]=digest(p)
    for lib in ("small_delta_rcc/library","experiments/slider_l1_initialization/run_susie_2026-11-19/environment/r_library"):
        require(path(lib).is_dir(),"Missing simulation library "+lib)
    expected = [r["gene"]+".rds" for r in read_table(path("results_em/iteration_018/manifest.csv"))]
    require(len(expected)==len(set(expected))==MIX_GENES,"Unexpected MIX manifest")
    for name in ("results","results_em/iteration_017/results","results_em/iteration_018/results"):
        p = path(name)
        require(p.is_dir() and not p.is_symlink(),"Missing physical baseline or MIX directory "+name)
        with os.scandir(str(p)) as it:
            actual = {v.name for v in it if v.name.endswith(".rds") and v.is_file(follow_symlinks=False)}
        require(not set(expected)-actual,"Missing baseline or MIX genes in "+name)
        z[name]=len(actual)
    pointer = "slider_fit_npmle_unimod/summaries/followup/enrichment/latest_verified.txt"
    current = path(pointer).read_text(encoding="utf-8-sig").strip()
    require(re.fullmatch("slider_fit_npmle_unimod/summaries/followup/enrichment/[a-f0-9]{32}",current),
            "Unexpected verified enrichment pointer. Check the current study before migrating.")
    z["verified_enrichment"]=current
    z[pointer]=digest(path(current+"/annotations.csv"))
    return z


def save_map(root,folder,moves,links,stage,checks,counts):
    table(folder/"moves.csv",["old","new","kind","inode","sha256"],
          ((m["src"],m["dst"],"tree" if len(m["id"])==3 else "file",
            m["id"][1],m["id"][-1] if len(m["id"])>3 else "") for m in moves))
    table(folder/"navigation.csv",["alias","previous","new"],
          ((k,v["before"],v["after"] or "physical") for k,v in links.items()))
    header = ["scope = "+stage,"physical moves = "+str(len(moves)),
              "updated navigation links = "+str(len(links)),
              "scripts and references = "+str(counts),
              "deployment checks = "+str(checks)]
    (folder/"report.txt").write_text("\n".join(header)+"\n",encoding="utf-8")
    with zipfile.ZipFile(str(folder/"cleanup_review.zip"),"x",zipfile.ZIP_DEFLATED) as z:
        for name in ("moves.csv","decisions.csv","navigation.csv","report.txt",
                     "path_scripts.csv","path_references.csv"):
            z.write(str(folder/name),name)
    print("\n".join(header[:4]))
    print("Review",folder/"cleanup_review.zip")
