#!/usr/bin/env python3
"""Read-only status of the paired simulation, GTEx MIX 018 and follow-up.
From the RCC susie_mix root, run python3 check_progress.py [--logs].
Python 3.6+ standard library. No job submissions, writes or RDS reads.
"""
import argparse
from collections import Counter, defaultdict
import datetime
import getpass
import os
from pathlib import Path
import re
import subprocess
import zipfile

KEY = "775a3f3063e2bd32a134ce74390bf8ff"
SIM = Path("output/slider_small_delta/paired_snp_full")
BASE = Path("enrichment/comparison")
MAIN = ("65717570", "65717571", "65717572", "65717573")
FAILED = {"FAILED", "CANCELLED", "TIMEOUT", "OUT_OF_MEMORY", "NODE_FAIL",
          "BOOT_FAIL", "PREEMPTED", "DEADLINE", "REVOKED", "SPECIAL_EXIT"}


def present(path):
    try:
        return path.is_file() and path.stat().st_size > 0
    except FileNotFoundError:
        return False


def count(label, n, total):
    print("  {:<26} {:>6,} / {:<6,}  {:5.1f}%".format(label, n, total, 100*n/total))


def archive(path, required):
    if not present(path):
        return "waiting"
    try:
        with zipfile.ZipFile(str(path)) as z:
            return ("index OK" if all(z.getinfo(p).file_size for p in required)
                    else "empty table")
    except (OSError, KeyError, zipfile.BadZipFile):
        return "incomplete or still writing"


def slurm(argv):
    try:
        result = subprocess.run(argv, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                universal_newlines=True, timeout=25)
    except (OSError, subprocess.TimeoutExpired) as e:
        print("  {} unavailable ({})".format(argv[0], e))
        return []
    if result.returncode:
        print("  {} unavailable ({})".format(argv[0], result.stderr.strip()[:180]))
        return []
    return result.stdout.splitlines()


def queue(ids):
    # Combine terminal accounting with live task states. Never count compressed
    # ranges, parent array records or .batch/.extern steps as finished tasks.
    states = defaultdict(dict)
    reasons = defaultdict(Counter)
    records = slurm(["sacct", "-X", "-n", "-P", "-j", ",".join(ids),
                     "-o", "JobID%48,State%40,ExitCode"])
    for line in records:
        pieces = line.strip().split("|")
        if len(pieces) < 3 or not pieces[1].strip():
            continue
        job, state, code = [s.strip() for s in pieces[:3]]
        match = re.fullmatch(r"(\d+)(?:_(\d+))?", job)
        if not match or match[1] not in ids:
            continue
        state = state.split()[0].rstrip("+")
        if state == "COMPLETED" and code not in ("", "0:0"):
            state = "FAILED"
        states[match[1]][match[2]] = state
    for line in slurm(["squeue", "-h", "-r", "-u", os.getenv("USER") or getpass.getuser(),
                       "-o", "%F|%K|%T|%R"]):
        fields = [s.strip() for s in line.split("|", 3)]
        if len(fields) != 4 or fields[0] not in ids:
            continue
        job, task, state, reason = fields
        task = task if task.isdigit() and task != "4294967294" else None
        states[job][task] = state
        if state == "PENDING":
            reasons[job][reason.strip("()")] += 1
    return states, reasons


def print_jobs(jobs, show_logs):
    states, reasons = queue([j for _, j, _, _ in jobs])
    for label, job, folder, prefix in jobs:
        tasks = states[job]
        if any(t is not None for t in tasks):
            tasks.pop(None, None)
        summary = Counter(tasks.values())
        status = ", ".join("{} {}".format(n, state) for state, n in summary.most_common())
        why = ", ".join("{} {}".format(n, k) for k, n in reasons[job].most_common(3))
        print("  {}  {:<18} {}{}".format(job, label, status or "no Slurm record",
                                        " (" + why + ")" if why else ""))
        bad = [t for t, s in tasks.items() if s in FAILED]
        if bad:
            sample = [job + ("_" + t if t else "") for t in bad[:6]]
            print("    Check " + ", ".join(sample) + (" ..." if len(bad) > 6 else ""))
        if show_logs or bad:
            if bad and bad[0]:
                paths = [folder / "{}_{}_{}.log".format(prefix, job, bad[0])]
            else:
                paths = list(folder.glob("{}_{}_*.log".format(prefix, job)))
            try:
                if paths:
                    path = max(paths, key=lambda f: f.stat().st_mtime)
                    with path.open("rb") as f:
                        f.seek(max(0, path.stat().st_size-4096))
                        tail = f.read().decode("utf-8", "replace").strip().splitlines()
                    print("    " + str(path))
                    for line in tail[-(5 if bad else 2):]:
                        print("    " + line[:200])
            except OSError as e:
                print("    Log unavailable ({})".format(e))
    return states


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--logs", action="store_true", help="tail the newest log per job")
    parser.add_argument("--key", default=os.getenv("MIX18_KEY"))
    parser.add_argument("--run", help="specific follow-up run ID, default latest.txt")
    options = parser.parse_args()
    pointer = BASE/"mix18_segdup/recovery_key.txt"
    if options.key is None:
        options.key = pointer.read_text().strip() if present(pointer) else KEY
    if not re.fullmatch("[0-9a-f]{32}", options.key):
        parser.error("Expected a 32-character study key")
    if not (SIM.is_dir() or Path("rcc_segdup/studies.sh").is_file() or BASE.is_dir()):
        parser.error("Run from /project2/mstephens/wdenault/susie_mix")
    mix = Path("summary/susie_mix/iteration_018_snp") / options.key
    enr = BASE / "mix18_segdup" / options.key
    follow = BASE / "mix18_followup" / options.key
    jobs = [("simulation", MAIN[0], SIM, "worker"),
            ("simulation report", MAIN[1], SIM, "report")]
    stages = {"audit": ("eligibility audit", "mx18audit"), "worker": ("GTEx enrichment", "mx18"),
              "report": ("enrichment report", "mx18report")}
    tracked = {"worker": MAIN[2], "report": MAIN[3]} if options.key == KEY else {}
    if present(enr/"recovery_jobs.tsv"):
        for line in (enr/"recovery_jobs.tsv").read_text().splitlines():
            pair = line.split()
            if len(pair) == 2 and pair[0] in stages and pair[1].isdigit():
                tracked[pair[0]] = pair[1]
    for stage in ("audit", "worker", "report"):
        if stage in tracked:
            title, prefix = stages[stage]
            jobs.append((title, tracked[stage], enr.parent/"logs", prefix))
    print("RCC status at {}  |  read only".format(datetime.datetime.now().astimezone().strftime(
        "%Y-%m-%d %H:%M:%S %Z")))
    print("\n1  Paired simulation")
    reps, blocks = 0, 0
    for i in range(1, 401):
        folder = SIM / "rep_{:04d}".format(i)
        if present(folder/"complete.rds"):
            reps += 1
            blocks += 28
        elif folder.is_dir():
            blocks += sum(present(f) for f in folder.glob("block_[0-9][0-9][0-9].rds")
                          if 1 <= int(f.stem[-3:]) <= 28)
    count("Replicates complete", reps, 400)
    count("Datasets checkpointed", 5*blocks, 56000)
    summary = SIM/"summary"
    results = ["mix_purity_contrasts.csv", "paired_power_coverage.csv",
               "paired_delta_calls.csv", "mix_dosage_pooled.csv"]
    tables = sum(present(summary/f) for f in results)
    plots = [sum(present(summary/m/"figures"/("small_delta_by_pve" + suffix + ".pdf"))
                 for suffix in ("", "_k1", "_by_sign"))
             for m in ("npmle", "uniform")]
    print("  Key tables {}/4    Simulation PDFs   NPMLE {}/3   uniform {}/3".format(tables, *plots))
    print("\n2  GTEx four-method enrichment and SNP-collapsed MIX")
    if options.key != KEY:
        print("  Run key          " + options.key)
        if "audit" in tracked:
            print("  Checkpoint audit " + ("verified" if present(mix/"recovery_ready.rds") else "pending"))
        elif not tracked:
            print("  No recovery job IDs recorded for this key.")
    chunks = sum(present(mix/"chunks"/"chunk_{:03d}.rds".format(i)) for i in range(1,299))
    count("Chunks saved", chunks, 298)
    files = ["regions.csv", "overlaps.csv", "mix_cs.csv", "additive_cs.csv", "members.csv"]
    print("  Core CS tables {}/5".format(sum(present(mix/"tables"/f) for f in files)))
    parent = archive(enr/"review.zip", ["cs_counts.csv", "all/cs_scores.csv", "no_segdup/cs_scores.csv"])
    print("  Enrichment ZIP  " + parent)
    print("\n3  Stratified enrichment and colocalization")
    run = options.run
    if run is None and present(follow/"latest.txt"):
        run = (follow/"latest.txt").read_text().strip()
    if run and not re.fullmatch(r"\d{8}T\d{6}_\d+", run):
        parser.error("Invalid follow-up run ID")
    folder = follow/run if run else None
    if folder is None:
        print("  No latest.txt for this key. Follow-up submission is unconfirmed.")
    else:
        print("  Run " + run)
        stages = ("prepare", "cs", "recurrence", "pilot", "worker", "coloc", "pack")
        seen = {}
        if present(folder/"jobs.tsv"):
            for row in (folder/"jobs.tsv").read_text().splitlines():
                pair = row.split()
                if len(pair) == 2 and pair[0] in stages and pair[1].isdigit():
                    seen[pair[0]] = pair[1]
        missing = [s for s in stages if s not in seen]
        if missing:
            print("  Missing job IDs in jobs.tsv for " + ", ".join(missing))
        for s in stages:
            if s in seen:
                jobs.append(("follow "+s, seen[s], folder/"logs", "mf_"+s))
        markers = [("plan", "cache/plan.rds"), ("CS strata", "tables/cs/slider_minus_mix.csv"),
                   ("recurrence", "tables/recurrence/member_enrichment.csv"),
                   ("pilot audit", "tables/audit/pilot.csv"), ("coloc", "tables/coloc/bf_audit.csv")]
        found = [name for name, f in markers if present(folder/f)]
        print("  Files present   " + ", ".join(found) if found else "  Waiting for outputs")
        count("Coloc batches saved", sum(present(folder/"cache"/"worker_{:03d}.rds".format(i))
                                          for i in range(1,33)), 32)
        final = archive(folder/"review.zip", ["tables/coloc/coloc_pairs.csv",
                         "tables/cs/cs_estimates.csv", "tables/recurrence/member_enrichment.csv"])
        print("  Follow-up ZIP  " + final)
    print("\nSlurm jobs   (latest ID per follow-up stage)")
    states = print_jobs(jobs, options.logs)
    print("\nOutputs   (check report and pack jobs for COMPLETED)")
    if not (tables or reps == 400 or present(mix/"tables/regions.csv") or
            parent == "index OK" or (folder and final == "index OK")):
        print("  Waiting for report files.")
    if tables or reps == 400:
        print("  " + str(summary))
    if present(mix/"tables/regions.csv"):
        print("  " + str(mix/"tables"))
    if parent == "index OK":
        print("  " + str(enr/"review.zip"))
    if folder and final == "index OK":
        print("  " + str(folder/"review.zip"))
    if folder is None and options.key == KEY:
        state = states[MAIN[3]].get(None)
        if state in ("RUNNING", "PENDING", "CONFIGURING"):
            print("If not yet submitted, queue once with   bash mix18_followup/run.sh start " + MAIN[3])
        elif parent == "index OK" and state == "COMPLETED":
            print("If not yet submitted, launch once with   bash mix18_followup/run.sh start")
    print("Checkpoint counts track work saved. A ZIP index check does not validate the statistics.")


if __name__ == "__main__":
    main()
