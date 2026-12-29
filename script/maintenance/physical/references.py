"""Read-only static dependency audit for RCC migration (Python 3.6+).

Use audit(root, mapping, out) with a fresh report directory. Paths and marker
labels only, never source snippets. One entry per distinct hint per line.
The hints include scheduler directives and may include comments or examples.
They cannot establish that dynamically assembled paths or stored RDS plans work.
"""
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import re
import stat
from zipfile import ZipFile


# Existing deployments are covered by scripts.csv, including extensionless jobs.
# Discover loose scripts and new deployments without walking the fit trees.
CODE_DIRS = ("script", "job", "delta_mix_snp", "enrich_segdup", "enrich_mix18",
             "rcc_layout", "rcc_segdup", "delta_paired", "delta_zero", "delta_uniform",
             "small_delta", "small_delta_rcc", "slider_secondary")
SKIP = {"library", "r_library", ".git", "__pycache__", "vendor", "node_modules",
        "data", "output", "outputs", "results", "logs", "inventory", "tmp", "temp"}
EXT = set((".r .s .rscript .rmd .rnw .ipynb .qmd .rpres .rhtml .py .pyw .pyx .sh .bash "
           ".zsh .ksh .csh .tcsh .fish .job .sbatch .slurm .pbs .sge .qsub .smk .nf .wdl "
           ".cwl .mk .c .cc .cpp .cxx .h .hpp .f .f90 .rs .java .awk .ps1 .psm1 .cmd .bat "
           ".pl .pm .sql .jl .m .js .ts .lua .rb .do .sas").split())
PRIVATE = re.compile(r"(^|[/_.-])(password|passwd|credentials?|private.key|secrets?|access.token|"
                     r"api.key|id_rsa|id_ed25519|renviron|netrc|ssh|aws|env)([/_.-]|$)", re.I)
KINDS = ("absolute", "project_root", "relative", "dynamic")
DYNAMIC = re.compile(
    r"(?P<scheduler>--chdir\b|#SBATCH\s+-D\b|\bSLURM_SUBMIT_DIR\b)"
    r"|(?P<cwd>\b(?:getwd|setwd|getcwd|chdir|cwd)\s*\(|\bpwd\b|\bcd\s+|\bPWD\b)"
    r"|(?P<script_location>__file__|\bBASH_SOURCE\b|--file=|\$0\b|\bgetsrcfilename\s*\()"
    r"|(?P<canonicalize>\b(?:normalizePath|realpath|readlink|resolve)\b)"
    r"|(?P<root_variable>\b(?:SUSIE_MIX_PROJECT_DIR|PROJECT_ROOT|PROJECT_DIR)\b)")
JOIN = re.compile(r"\b(?:file\.path|os\.path\.join|Path)\s*\([^()]*\)")
ADJACENT = re.compile(r"""["']\s*,\s*["']""")


def _safe(s):
    return (bool(s) and not any(c in s for c in "\\:\0\r\n")
            and all(p not in ("", ".", "..") for p in s.split("/")))


def _source(rel, indexed=False):
    name = rel.rsplit("/", 1)[-1].lower()
    if not _safe(rel) or PRIVATE.search(rel) or name.endswith(("sums", "sums.txt")):
        return False
    ext = os.path.splitext(name)[1]
    return (ext in EXT or name == ".rprofile" or
            (not ext and not name.startswith(".") and
             (indexed or rel.startswith("job/") or name in ("configure", "makefile", "snakefile")
              or name.startswith(("run_", "submit_", "launch_", "start_")))))


def _translate(path, mapping):
    key = path
    while key:
        if key in mapping:
            return mapping[key] + path[len(key):]
        key = key.rpartition("/")[0]
    return path


def _status_reader(root):
    """Cache directory checks, and reject links in *any* path component."""
    directories = {"": "directory"}

    def status(rel):
        if rel in directories:
            return directories[rel]
        parent = status(rel.rpartition("/")[0])
        if parent != "directory":
            return parent if parent != "file" else "missing"
        try:
            info = (root / rel).lstat()
        except FileNotFoundError:
            return "missing"
        except OSError:
            return "error"
        if stat.S_ISLNK(info.st_mode) or getattr(info, "st_file_attributes", 0) & 0x400:
            return "link"
        if stat.S_ISDIR(info.st_mode):
            directories[rel] = "directory"
            return "directory"
        return "file" if stat.S_ISREG(info.st_mode) else "special"
    return status


def _scripts(root, mapping, status):
    paths = {}
    review = "inventory/rcc/review.zip"
    if status(review) == "file":
        with ZipFile(str(root / review)) as z:
            for table in ("scripts.csv", "jobs.csv"):
                if table not in z.namelist():
                    continue
                with z.open(table) as raw:
                    for row in csv.DictReader(io.TextIOWrapper(raw, encoding="utf-8-sig")):
                        path = row["path"]
                        if not _safe(path):
                            raise ValueError("Unsafe inventory path in " + table)
                        job = table == "jobs.csv" or row.get("job") == "1"
                        prev = paths.get(path, (False, ""))
                        paths[path] = (job or prev[0], row.get("sha256") or prev[1])
    indexed = set(paths)
    reverse = {v: k for k, v in mapping.items()}

    def discover(folder):
        if status(folder) != "directory":
            return
        with os.scandir(str(root / folder)) as entries:
            for e in entries:
                rel = (folder + "/" if folder else "") + e.name
                if not _safe(rel) or e.name.lower() in SKIP:
                    continue
                old = _translate(rel, reverse)
                if old in paths:
                    continue
                if _source(old) and status(rel) == "file":
                    paths[old] = (old.startswith("job/"), "")
                elif folder and not e.name.startswith(".") and status(rel) == "directory":
                    discover(rel)
    discover("")
    for folder in CODE_DIRS:
        physical = _translate(folder, mapping)
        discover(folder if status(folder) == "directory" else physical)
    return paths, indexed


def _matcher(root, mapping):
    # Identify the RCC project as well as common alternative absolute roots.
    # A bare variable named "output" or "data" is not a path.
    absolute = re.compile(r"""(?<![\w./-])(?:%s|(?:[A-Za-z]:)?/(?:[\w.-]+/)*susie_mix)(?=$|[/\s"'),}])"""
                          % re.escape(root.as_posix()))
    # Dispatch by leading token. The mapping can include thousands of job
    # logs, so trying every path at each word boundary is too expensive.
    token = re.compile(r"[\w.-]+")
    groups = {}
    for src in sorted(mapping, key=lambda n: (-len(n), n)):
        head = token.match(src)
        if head:
            groups.setdefault(head.group(), []).append(re.escape(src))
    routes = {k: re.compile(r"""(?:%s)(?=$|[/\s"',;)\]}])""" % "|".join(v))
              for k, v in groups.items()}
    relative = re.compile(
        r"(?<![\w./-])(?P<base>(?:\$\{?\w+\}?/)?(?:\.{1,2}/)*)(?P<head>[\w.-]+)")

    def matches(line):
        line = line.replace("\\ ", " ").replace("\\\\", "/").replace("\\", "/")
        # Joining adjacent literal arguments keeps nested mappings visible
        # in file.path(root, "script", "analysis", "example.R").
        line = JOIN.sub(lambda m: ADJACENT.sub("/", m.group()), line)
        occupied = []
        for hit in absolute.finditer(line):
            at = hit.end()+1
            head = token.match(line, at) if line[at-1:at] == "/" else None
            route = routes.get(head.group()) if head else None
            sub = route.match(line, at) if route else None
            occupied.append((hit.start(), sub.end() if sub else hit.end()))
            if sub:
                yield "absolute", sub.group(), "literal"
            else:
                yield "project_root", "", "literal"
        consumed = -1
        for hit in relative.finditer(line):
            start = hit.start()
            route = routes.get(hit.group("head"))
            if not route or start < consumed or any(lo <= start < hi for lo, hi in occupied):
                continue
            m = route.match(line, hit.start("head"))
            if not m:
                continue
            consumed = m.end()
            src = m.group()
            before = line[start-1] if start else ""
            after = line[m.end():m.end()+1]
            if before in ("'", '"') and after.isspace():
                continue
            if hit.group("base") or after == "/" or before in ("'", '"', "=") or "/" in src \
                    or "." in src or re.search(r"\b(?:cd|sbatch|bash|source)\s+$", line[:start]):
                yield "relative", src, "variable" if hit.group("base").startswith("$") else "literal"
        for m in DYNAMIC.finditer(line):
            yield "dynamic", "", m.lastgroup
    return matches


def audit(root, mapping, out):
    """Inventory indexed scripts + recently installed releases, before or after a move."""
    root = Path(root).resolve(strict=True)
    out = Path(out)
    paths = dict(mapping)
    if any(not _safe(p) for pair in paths.items() for p in pair):
        raise ValueError("Expected relative POSIX paths in the migration map.")
    for p in ("results", "data", "script", "job", "workflows", "experiments"):
        paths.setdefault(p, p)
    status = _status_reader(root)
    scripts, indexed = _scripts(root, paths, status)
    matches = _matcher(root, paths)
    counts = dict.fromkeys(KINDS, 0)
    counts.update(indexed=len(indexed), scanned=0, jobs=0, changed=0, missing=0, skipped=0, errors=0)
    out.mkdir(parents=True, exist_ok=True)
    with (out/"path_scripts.csv").open("x", encoding="utf-8", newline="") as a, \
            (out/"path_references.csv").open("x", encoding="utf-8", newline="") as b:
        checks, hits = csv.writer(a), csv.writer(b)
        fields = ["script", "current", "job"]
        checks.writerow(fields + ["indexed", "status", "sha256", "changed"] + list(KINDS))
        hits.writerow(fields + ["line", "kind", "original", "destination", "marker"])
        for old, (job, previous) in sorted(scripts.items()):
            current = old
            state = status(old) if _source(old, indexed=True) else "excluded"
            if state in ("link", "missing"):
                current = _translate(old, paths)
                if current != old:
                    state = status(current)
            digest, changed = "", False
            n = dict.fromkeys(KINDS, 0)
            if state == "file":
                try:
                    with (root/current).open("rb") as f:
                        raw = f.read(16*1024*1024 + 1)
                    if len(raw) > 16*1024*1024 or b"\0" in raw:
                        state = "oversize_or_binary"
                    else:
                        digest = hashlib.sha256(raw).hexdigest()
                        changed = old in indexed and digest != previous
                        text = raw.decode("utf-8-sig", errors="replace")
                        if old.lower().endswith(".ipynb"):
                            text = "\n".join("".join(c["source"]) for c in json.loads(text)["cells"]
                                             if c["cell_type"] == "code")
                        state = "scanned"
                except (OSError, ValueError, KeyError, TypeError):
                    state = "error"
            if state == "scanned" and not job:
                job = bool(re.search(r"^\s*#(?:SBATCH|PBS|\$ -|BSUB)\s*", text, re.M))
            label = [old, current, int(job)]
            if state == "scanned":
                counts["scanned"] += 1
                counts["changed"] += int(changed)
                counts["jobs"] += int(job)
                for line, s in enumerate(text.splitlines(), 1):
                    for k, src, marker in sorted(set(matches(s))):
                        n[k] += 1
                        counts[k] += 1
                        hits.writerow(label + [line, k, src, paths.get(src, ""), marker])
            else:
                category = {"missing":"missing", "error":"errors"}.get(state, "skipped")
                counts[category] += 1
            checks.writerow(label + [int(old in indexed), state, digest, int(changed)]
                            + [n[k] for k in KINDS])
    return counts
