"""Login-node dispatcher for the frozen GTEx primary coding study (Python 3.6+)."""
import argparse
import datetime
import fcntl
import getpass
import hashlib
import os
from pathlib import Path
import re
import subprocess
import sys
from collections import Counter

KIT = Path("primary_gw_01")
SCAN = Path("slider_fit_npmle_unimod")
MODES = ("pilot", "screen", "census")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_hashes(dest, files):
    with dest.open("x") as stream:
        for path in files:
            stream.write("{}  {}\n".format(sha(path), path.as_posix()))


def query(args):
    return subprocess.check_output(args, universal_newlines=True)


def queue(prefix):
    lines = query(["squeue", "-h", "-u", getpass.getuser(), "-o", "%i|%j|%T|%M|%R"])
    return [s for s in lines.splitlines() if "|" in s and s.split("|")[1].startswith(prefix)]


def task_ids(out):
    rows = (out/"tasks.tsv").read_text().splitlines()
    ids = [line.split("\t", 1)[0] for line in rows]
    if not rows or ids != [str(i) for i in range(1, len(rows)+1)]:
        raise ValueError("tasks.tsv must start at 1 and have one row per sequential task.")
    return ids


def pending(out, ids):
    return [t for t in ids if not ((out/"done"/(t+".ok")).is_file()
            and (out/"done"/(t+".ok")).stat().st_size)]


def display(out, prefix):
    ids = task_ids(out)
    todo = pending(out, ids)
    print("Output", out, "| tasks finished {}/{}".format(len(ids)-len(todo),len(ids)))
    if todo:
        print("First unfinished task IDs", " ".join(todo[:20]))
    if (out/"jobs.tsv").exists():
        jobs = (out/"jobs.tsv").read_text().splitlines()[1:]
        print("Most recent submissions (UTC, attempt, stage, job, log pattern)")
        print("\n".join(jobs[-3:]))
        if jobs:
            ids = ",".join(j.split("\t")[3] for j in jobs[-3:])
            try:
                accounting = query(["sacct", "-X", "-P", "-n", "-j", ids,
                                    "-o", "JobID,State,ExitCode,Elapsed"])
                rows = [r.split("|") for r in accounting.splitlines() if r.count("|") >= 3]
                print("Accounting by state", dict(Counter(r[1] for r in rows)))
                failures = [r for r in rows if r[1] not in
                            ("RUNNING","PENDING","CONFIGURING","COMPLETING","COMPLETED") or
                            (r[1]=="COMPLETED" and r[2]!="0:0")]
                for r in failures[:10]:
                    print("Inspect job", *r[:4])
            except (OSError, subprocess.CalledProcessError):
                print("Accounting unavailable. Check jobs.tsv and logs.")
    active = queue(prefix)
    print("Active jobs", len(active), "(pending array entries may be grouped)")
    for row in active[:12]:
        print(row)
    if (out/"review.zip").is_file():
        print("Archive", out/"review.zip", "— verify collector COMPLETED 0:0 before syncing.")
    elif not active:
        print("No completed archive. Inspect jobs.tsv and logs, then use resume.")


def launch(out, prefix, limit, batch):
    hours = int(os.environ.get("GW_HOURS", "23"))
    if not 1 <= hours <= 168:
        raise ValueError("Use GW_HOURS=1..168 within your partition's walltime limit.")
    subprocess.check_call(["sha256sum", "--quiet", "-c", str(out/"inputs.sha256")])
    if (out/"review.zip").exists():
        raise ValueError("review.zip already exists. Use status and check the collector log.")
    if queue(prefix):
        raise ValueError("This run already has active jobs. Use status before resuming.")
    ids = task_ids(out)
    todo = pending(out, ids)
    selected = todo[:batch]
    attempt = datetime.datetime.utcnow().strftime("%Y%m%dT%H%M%S%f")
    work = out/"attempts"/attempt
    work.mkdir()
    (work/"pending.txt").write_text("".join(t+"\n" for t in selected))
    write_hashes(work/"inputs.sha256", [out/"inputs.sha256", work/"pending.txt"])
    token = sha(work/"inputs.sha256")
    (out/"current_attempt").write_text(attempt+"\n")
    print("Output", out, "| planned", len(ids), "| unfinished", len(todo),
          "| in this submission", len(selected), flush=True)

    def submit(stage, *opts):
        log = out/"logs"/(stage+("_%A_%a.log" if stage=="worker" else "_%j.log"))
        args = ["sbatch", "--parsable", "--account=pi-dfreedman", "--partition=caslake",
                "--qos=caslake", "--nodes=1", "--ntasks=1", "--cpus-per-task=1", "--mem=24G",
                "--time="+(str(hours)+":00:00" if stage=="worker" else "02:00:00"),
                "--job-name="+prefix+stage, "--chdir="+str(Path.cwd()),
                "--output="+str(log), "--open-mode=append", *opts,
                str(KIT/"slurm.sh"), stage, str(out), attempt, token]
        (work/(stage+".args")).write_text("\n".join(args)+"\n")
        raw = query(args)
        (work/(stage+".reply")).write_text(raw)
        found = re.findall(r"(?m)^[ \t]*([0-9]+)(?:;[^\s]+)?[ \t]*$", raw)
        if len(found)!=1:
            raise ValueError("Unclear sbatch response {!r}. Check status before resuming.".format(raw))
        job = found[0]
        with (out/"jobs.tsv").open("a") as f:
            stamp = datetime.datetime.utcnow().isoformat()+"Z"
            f.write("\t".join([stamp, attempt, stage, job, str(log)])+"\n")
        print(stage, job, "log", str(log).replace("%A",job).replace("%j",job), flush=True)
        return job

    setup = submit("setup")
    setup_dep = ("--dependency=afterok:"+setup, "--kill-on-invalid-dep=yes")
    if selected:
        array = "--array=1-{}%{}".format(len(selected), min(limit,len(selected)))
        worker = submit("worker", *setup_dep, array)
        if len(selected)==len(todo):
            submit("collect", "--dependency=afterany:"+worker)
        else:
            print("Partial batch. Once the array finishes use resume for the remaining tasks.")
    else:
        submit("collect", *setup_dep)


def main():
    os.umask(0o077)
    parser = argparse.ArgumentParser(prog="bash primary_gw_01/submit.sh")
    parser.add_argument("action", choices=MODES+("status","resume"))
    parser.add_argument("tag", help="new run tag, or existing tag with status/resume")
    parser.add_argument("parallel", type=int, nargs="?", default=8)
    args = parser.parse_args()
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_]{0,47}",args.tag):
        parser.error("Choose a short run tag with letters, digits and underscores.")
    batch = int(os.environ.get("GW_BATCH","950"))
    if not 1 <= batch <= 950 or not 1 <= args.parallel <= 950:
        parser.error("Use 1..950 for GW_BATCH and parallelism.")
    out = Path("summary/analysis")/("primary_gw_01_"+args.tag)
    prefix = "pgw"+hashlib.sha256(str(out.resolve()).encode()).hexdigest()[:10]+"_"
    if args.action=="status":
        display(out,prefix)
        return
    for path in (SCAN/"current/manifest.rds",SCAN/"runtime/scan/scan_core.R",
                 SCAN/"runtime/scan/fit_helpers.R",SCAN/"runtime/scan/slide_prior_em_utils.R",
                 KIT/"run.R", KIT/"plan.py", KIT/"collect.py", KIT/"slurm.sh"):
        if not path.is_file():
            raise ValueError("Missing project input "+str(path))
    if args.action in MODES:
        if out.exists():
            raise ValueError("Run {} already exists. Use status, resume or a new tag.".format(out))
        out.mkdir(parents=True)
        subprocess.check_call([sys.executable, "-B", str(KIT/"plan.py"), args.action, str(out)])
        task_ids(out)
        for sub in ("logs","done","attempts"):
            (out/sub).mkdir(exist_ok=True)
        (out/"run_mode.txt").write_text(args.action+"\n")
        (out/"jobs.tsv").write_text("submitted_utc\tattempt\tstage\tjob_id\tlog_pattern\n")
        write_hashes(out/"inputs.sha256",
                     [KIT/"SHA256SUMS", out/"run_mode.txt", out/"tasks.tsv", out/"plan.csv"])
    with (out/"submit.lock").open("a") as lock:
        try:
            fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:
            raise ValueError("This run is busy. Use status and wait for active jobs.")
        launch(out,prefix,args.parallel,batch)
    print("bash primary_gw_01/submit.sh status", args.tag)


if __name__=="__main__":
    try:
        main()
    except (ValueError,OSError,subprocess.CalledProcessError) as exc:
        sys.exit("Submission or status failed: "+str(exc))

