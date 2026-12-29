#!/usr/bin/env python3
"""Inventory a susie_mix checkout without loading fits or executing project code.

Python 3.6+ standard library. Run from the project root, for example
    python3 inventory.py --root . --out inventory/rcc
Only the new report directory is written. Paths in the tables are relative to
the scanned root. The full files table streams to disk, even for large scans.
"""
import argparse
import csv
import datetime
import hashlib
import json
import os
from pathlib import Path
import re
import stat
import subprocess
import sys
from collections import Counter
from contextlib import ExitStack
from functools import lru_cache


MARKER = ".susie_mix_inventory"
LIMIT = 1024 * 1024  # limit static hints, but hash complete script files
LANG = {}
for language, endings in [
        ("R", ".r .s .rscript .rprofile .rmd .rnw"),
        ("notebook", ".ipynb .qmd .rpres .rhtml"),
        ("Python", ".py .pyw .pyx"),
        ("shell", ".sh .bash .zsh .ksh .csh .tcsh .fish"),
        ("scheduler", ".job .sbatch .slurm .pbs .sge .qsub"),
        ("workflow", ".smk .nf .wdl .cwl .mk"),
        ("compiled", ".c .cc .cpp .cxx .h .hpp .f .f90 .rs .java"),
        ("other", ".awk .ps1 .psm1 .cmd .bat .pl .pm .sql .jl .m .js .ts .lua .rb .do .sas")]:
    for ext in endings.split():
        LANG[ext] = language
SPECIAL = {"makefile", "snakefile", "dockerfile", "justfile", "configure", "rprofile", "nextflow.config"}
SECRET = re.compile(r"(^|[/_.-])(password|passwd|credential[s]?|private.key|secret[s]?|access.token|api.key|id_rsa|id_ed25519|renviron|netrc|ssh|aws|env)([/_.-]|$)", re.I)
JOBS = re.compile(r"(^|/)(job[s]?|slurm|sbatch)([/_-]|$)", re.I)
SCRIPTS = re.compile(r"(^|/)(scripts?|jobs?|slurm|sbatch|bin|workflow[s]?)([/_-]|$)", re.I)
JOB_NAME = re.compile(r"(^|[_-])(?:job|sbatch|slurm_script)$", re.I)
ENTRY = re.compile(r"^(?:start|run|submit|launch|resume|recover|restart|continue|em|worker|"
                   r"controller|driver|dispatch|preflight|pilot|rerun|finish|retry|requeue|"
                   r"schedule|setup|cleanup|repair|summarize)(?:$|[_-])", re.I)
CHECKSUM = re.compile(r"(?:^|[_-])(?:sha(?:1|256|512)|md5)(?:sums?)?$", re.I)
EM = re.compile(r"(^|[/_.-])(em|squarem|minibatch|online|informed|prior_history|iteration_summary)([/_.-]|$)", re.I)
ITERATION = re.compile(r"(?:^|[_-])(?:iter(?:ation)?|round)[_-]?(\d+)(?:$|[_-])", re.I)
META = re.compile(r"(^|[_.-])(summary|manifest|settings|config|history|priors?|prior_history|runtime|timing|loglik|elbo|progress|trace|convergence|job_id|audit|owner|decision|sessioninfo|versions?|status|complete|metadata|plan|readme)([_.-]|$)", re.I)
DIRECTIVE = re.compile(r"^\s*#(?:SBATCH|PBS|\$ -|BSUB)\s*", re.M)
PACKAGES = re.compile(r"""\b(?:library|require|requireNamespace|loadNamespace)\s*\(\s*(?:package\s*=\s*)?['"]?([A-Za-z][\w.]*)|\b([A-Za-z][\w.]*)::|^\s*(?:from|import)\s+([A-Za-z_][\w.]*)""", re.M)
REFERENCE = re.compile(r"""(?P<how>\b(?:sys\.)?source\s*\(?\s*|\b(?:Rscript|sbatch|bash|sh|python[23]?)\s+(?:-[\w.-]+\s+)*|\b(?:include|child)\s*[=:]\s*)['"]?(?P<value>[^\s'"\x60,;()<>|&]+)""")
CODE_PATH = re.compile(r"""['"]([^'"\r\n]{1,300}\.(?:[rR]|[rR]md|py|sh|bash|sbatch|slurm|ipynb|qmd))['"]""")
TABLES = {
    "files": "path directory group kind bytes modified_utc",
    "directories": "path files bytes scripts jobs subdirectories links direct_files earliest_file_utc latest_file_utc modified_utc errors",
    "scripts": "path role sha256 bytes modified_utc language job scheduler_directives packages references duplicate_of hint_scan",
    "references": "script reference",
    "em_history": "path iteration files bytes scripts jobs earliest_file_utc latest_file_utc metadata_files",
    "markers": "path bytes modified_utc",
    "links": "path target kind",
    "errors": "path operation reason",
}


@lru_cache(maxsize=4096)
def utc(seconds):
    return datetime.datetime.fromtimestamp(seconds, datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def display_time(value):
    return "" if value is None else utc(int(value))


def now():
    return datetime.datetime.now(datetime.timezone.utc)


def role(path, job):
    if job:
        return "batch job"
    for pattern, label in [
            ("test|check|audit|validat", "checks"),
            ("draft|brouillon", "draft"),
            ("plot|fig(ure)?|visual", "plot"),
            ("enrich|coloc|annotat", "enrichment"),
            ("summar|report|aggregat", "summary"),
            ("simulat|/sim/", "simulation"),
            ("recover|resume|restart", "recovery"),
            ("workflow|submit|launch|controller", "orchestration"),
            ("workhorse|fit|scan|prior", "model fitting")]:
        if re.search(pattern, path, re.I):
            return label
    return "EM" if EM.search(path) else "other"


def inspect_script(path):
    # Read only source files. Do not emit source lines, commands, arguments,
    # notebook outputs, data values, environment variables or file contents.
    digest = hashlib.sha256()
    with open(path, "rb") as f:
        first = f.read(LIMIT)
        digest.update(first)
        for chunk in iter(lambda: f.read(LIMIT), b""):
            digest.update(chunk)
    text = first.decode("utf-8-sig", errors="replace")
    status = "prefix" if len(first) == LIMIT else "complete"
    if path.lower().endswith(".ipynb"):
        try:
            text = "\n".join("".join(c.get("source", "")) for c in json.loads(text)["cells"]
                             if c.get("cell_type") == "code")
        except (ValueError, TypeError, AttributeError, KeyError):
            return digest.hexdigest(), False, [], [], "notebook hash only"
    scheduled = bool(DIRECTIVE.search(text))
    packages = sorted(set(next(x for x in m if x) for m in PACKAGES.findall(text)))
    refs = set()
    for raw in [m.group("value") for m in REFERENCE.finditer(text)] + CODE_PATH.findall(text):
        ref = raw.replace("\\", "/")
        # Keep static project references only. Discard external or dynamic paths.
        ref = re.sub(r"^\$\{?(?:project_dir|PROJECT_DIR|PROJECT_ROOT|ROOT|root)\}?/", "", ref)
        if "/susie_mix/" in ref:
            ref = ref.split("/susie_mix/", 1)[1]
        if (not ref.startswith(("/", "-")) and not SECRET.search(ref)
                and re.fullmatch(r"[\w. /+-]{1,300}", ref)
                and ("/" in ref or "." in ref or ref.lower() in SPECIAL)):
            refs.add(ref)
    return digest.hexdigest(), scheduled, packages, sorted(refs), status


def is_link(info):
    return stat.S_ISLNK(info.st_mode) or bool(getattr(info, "st_file_attributes", 0) & 0x400)


def language(name, path, info):
    lower = name.lower()
    ext = os.path.splitext(lower)[1]
    if lower in SPECIAL or lower == ".rprofile":
        return "entry point"
    if ext in LANG:
        return LANG[ext]
    # Many Midway submissions have neither a suffix nor an execute bit. Even
    # outside job/, their names often end in _job or use a bare verb (start).
    # Never unpack archives or classify executables with non-source suffixes.
    if not ext and not lower.startswith(".") and not CHECKSUM.search(lower):
        if JOB_NAME.search(lower):
            return "scheduler"
        if SCRIPTS.search(path) or ENTRY.match(lower) or info.st_mode & 0o111:
            return "extensionless candidate"
    return None


class Totals:
    def __init__(self):
        self.files = self.size = self.scripts = self.jobs = self.dirs = 0
        self.links = self.direct = self.errors = self.markers = 0
        self.first = self.last = None

    def times(self, earliest, latest):
        if earliest is not None:
            self.first = earliest if self.first is None else min(self.first, earliest)
            self.last = latest if self.last is None else max(self.last, latest)

    def include(self, child):
        for k in ("files", "size", "scripts", "jobs", "links", "dirs", "errors", "markers"):
            setattr(self, k, getattr(self, k) + getattr(child, k))
        self.dirs += 1
        self.times(child.first, child.last)


class Inventory:
    def __init__(self, root, out, writers):
        self.root, self.out, self.tables = root, out, writers
        self.top = {}
        self.hashes = {}
        self.roles = Counter()
        self.skipped = []
        self.dups = 0

    def error(self, totals, relative, op, exc):
        totals.errors += 1
        self.tables["errors"].writerow([relative, op, type(exc).__name__])

    def file(self, entry, parent, rel, info, totals):
        size = info.st_size
        totals.direct += 1
        totals.files += 1
        totals.size += size
        totals.times(info.st_mtime, info.st_mtime)
        mod = display_time(info.st_mtime)
        lang = language(entry.name, rel, info)
        ext = os.path.splitext(entry.name.lower())[1]
        kind = ext[1:] or "no suffix"
        if lang:
            totals.scripts += 1
            digest, scheduler, packages, refs, status = "", False, [], [], "metadata only"
            if not SECRET.search(rel):
                try:
                    digest, scheduler, packages, refs, status = inspect_script(entry.path)
                except OSError as exc:
                    self.error(totals, rel, "read script", exc)
            job = bool(scheduler or JOBS.search(rel) or lang == "scheduler")
            totals.jobs += int(job)
            kind = "job" if job else "script"
            purpose = role(rel, job)
            self.roles[purpose] += 1
            duplicate = self.hashes.get(digest, "")
            if digest:
                self.hashes.setdefault(digest, rel)
                self.dups += int(bool(duplicate))
            self.tables["scripts"].writerow([rel, purpose, digest, size, mod, lang, int(job),
                                            int(scheduler), "|".join(packages), len(refs), duplicate, status])
            self.tables["references"].writerows((rel, value) for value in refs)
        if META.search(entry.name) or CHECKSUM.search(entry.name):
            self.tables["markers"].writerow([rel, size, mod])
            totals.markers += 1
        group = rel.partition("/")[0] if "/" in rel else "."
        self.tables["files"].writerow([rel, parent, group, kind, size, mod])

    def walk(self, directory, path, modified):
        t = Totals()
        try:
            with os.scandir(directory) as entries:
                for e in entries:
                    rel = e.name if path == "." else path + "/" + e.name
                    if e.name == ".git" or e.path == self.out:
                        continue
                    try:
                        info = e.stat(follow_symlinks=False)
                        if is_link(info):
                            t.links += 1
                            try:
                                target = os.readlink(e.path)
                            except OSError as exc:
                                target = ""
                                self.error(t, rel, "read link", exc)
                            self.tables["links"].writerow([rel, target, "symlink" if
                                stat.S_ISLNK(info.st_mode) else "reparse point"])
                        elif stat.S_ISDIR(info.st_mode):
                            if os.path.lexists(os.path.join(e.path, MARKER)):
                                self.skipped.append(rel)
                                continue
                            child = self.walk(e.path, rel, info.st_mtime)
                            if path == ".":
                                self.top[rel] = child
                            t.include(child)
                        elif stat.S_ISREG(info.st_mode):
                            self.file(e, path, rel, info, t)
                        else:
                            self.tables["links"].writerow([rel, "", "special file"])
                    except OSError as exc:
                        self.error(t, rel, "inspect entry", exc)
        except OSError as exc:
            self.error(t, path, "list directory", exc)
        first, last = display_time(t.first), display_time(t.last)
        self.tables["directories"].writerow([path, t.files, t.size, t.scripts, t.jobs, t.dirs, t.links,
                                            t.direct, first, last, display_time(modified), t.errors])
        iteration = ITERATION.search(os.path.basename(path))
        if iteration or EM.search(path) or t.markers and path.count("/") <= 1:
            self.tables["em_history"].writerow([path, iteration.group(1) if iteration else "",
                                                t.files, t.size, t.scripts, t.jobs, first, last, t.markers])
        return t


def git_head(root):
    if not (root / ".git").is_dir() or is_link(os.lstat(str(root / ".git"))):
        return "unavailable"
    try:
        env = dict(os.environ, GIT_OPTIONAL_LOCKS="0", GIT_TERMINAL_PROMPT="0")
        raw = subprocess.check_output(["git", "-C", str(root), "rev-parse", "--verify", "HEAD"],
                                      env=env, timeout=10, stderr=subprocess.DEVNULL)
        value = raw.decode("ascii").strip()
        return value if re.fullmatch(r"[a-f0-9]{40,64}", value) else "unknown"
    except (OSError, ValueError, subprocess.SubprocessError):
        return "unavailable"


def overview(scan, t, start, commit):
    lines = [
        "# SuSiE project inventory", "",
        "Started {}. Finished {}. Git HEAD `{}`.".format(start, utc(int(now().timestamp())), commit),
        "",
        "**{:,} files** in {:,} subdirectories occupy {:.3f} GiB of logical file size. "
        "Found {:,} scripts and candidates including {:,} batch jobs, {:,} links and {:,} errors.".format(
            t.files, t.dirs, t.size / 2**30, t.scripts, t.jobs, t.links, t.errors),
        "",
        "Review errors.csv before treating these totals as complete." if t.errors else "No filesystem errors recorded.",
        "The script index contains {:,} repeated byte-identical files beyond the first copies. "
        "Identical content may have different roles depending on its location.".format(scan.dups),
        "", "## Top-level directories", "",
        "| Directory | Files | GiB | Scripts | Jobs | Links | Errors | Latest file (UTC) |",
        "|---|---:|---:|---:|---:|---:|---:|---|",
    ]
    for path, s in sorted(scan.top.items(), key=lambda item: (-item[1].size, item[0])):
        lines.append("| {} | {:,} | {:.3f} | {:,} | {:,} | {:,} | {:,} | {} |".format(
            path.replace("|","&#124;"), s.files, s.size/2**30, s.scripts, s.jobs, s.links, s.errors,
            display_time(s.last) or "empty"))
    lines += [
        "", "{:,} files live directly in the root.".format(t.direct),
        "", "## Script roles inferred from paths and scheduler directives", "",
        "| Role | Files |", "|---|---:|",
    ]
    lines.extend("| {} | {:,} |".format(k, n) for k, n in scan.roles.most_common())
    lines += [
        "", "## How to use the tables", "",
        "- **scripts.csv** lists scripts, notebooks, scheduler jobs and extensionless candidates. "
        "Compare SHA-256 values between RCC and the local inventory. A duplicate path points to the first copy encountered.",
        "- **references.csv** lists possible script dependencies inferred from literal paths. "
        "The source scan examines at most the first MiB for hints. Verify dynamic and relative paths before moving files.",
        "- **directories.csv** includes recursive totals and direct file counts. Nested rows overlap. "
        "The row named . covers the whole inspected tree.",
        "- **em_history.csv** lists EM and iteration directories and potential run roots. "
        "Use **markers.csv** to locate manifests, prior histories, timings and job IDs. "
        "Modification dates can reflect synchronization. Only the original logs can establish elapsed time or completion.",
        "- **files.csv** lists every regular file with its logical size and modification time. "
        "Hard-linked files count once per path. Archives are listed as individual files. Their contents are never unpacked.",
        "- **links.csv** lists links and special files. The scanner never descends through links or junctions. "
        "**errors.csv** records inaccessible entries.",
        "", "All inventory paths except link targets are relative to the selected project root. "
        "The scanner skips Git internals and its own report folders. "
        "The tables include filenames and local paths. Review them before sharing outside the project.",
    ]
    if scan.skipped:
        lines += ["", "## Earlier inventory folders omitted", ""] + ["- " + p for p in scan.skipped]
    return "\n".join(lines) + "\n"


def report_dir(root, requested):
    out = Path(os.path.abspath(str(requested)))
    if out == root or out in root.parents:
        raise ValueError("Choose a separate report directory.")
    for parent in [out] + list(out.parents):
        if os.path.lexists(str(parent)) and is_link(os.lstat(str(parent))):
            raise ValueError("Choose a report path that does not pass through a link.")
    if out.exists():
        stamp = now().strftime("%Y%m%dT%H%M%S%fZ")
        out = out / ("snapshot_" + stamp)
    out.mkdir(parents=True, exist_ok=False)
    (out / MARKER).touch(exist_ok=False)
    return out


def run(root, requested):
    root = Path(root).resolve(strict=True)
    if not root.is_dir():
        raise ValueError("Project root must be a directory.")
    start = utc(int(now().timestamp()))
    commit = git_head(root)
    out = report_dir(root, requested)
    print("Writing inventory to {}".format(out), flush=True)
    with ExitStack() as stack:
        writers = {}
        for name, header in TABLES.items():
            handle = stack.enter_context((out / (name+".csv")).open(
                "x", newline="", encoding="utf-8", errors="backslashreplace"))
            writers[name] = csv.writer(handle)
            writers[name].writerow(header.split())
        scan = Inventory(str(root), str(out), writers)
        totals = scan.walk(str(root), ".", root.stat().st_mtime)
    with (out / "README.md").open("x",encoding="utf-8",errors="backslashreplace") as f:
        f.write(overview(scan, totals, start, commit))
    print("{} files, {} scripts, {} jobs, {} links, {} errors.".format(
        totals.files, totals.scripts, totals.jobs, totals.links, totals.errors))
    return out, totals.errors


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--root", default=".", help="Project root (default current working directory)")
    p.add_argument("--out", help="New output folder relative to the working directory (default ROOT/inventory/rcc)")
    args = p.parse_args()
    try:
        _, errors = run(args.root, args.out or Path(args.root) / "inventory" / "rcc")
        return 2 if errors else 0
    except (OSError, ValueError) as exc:
        print("Inventory stopped: {}".format(exc), file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
