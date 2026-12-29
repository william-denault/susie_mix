"""Conservative static checks for reorganizing the three flat legacy folders.

Only direct scripts in the root, job/ and script/analysis/ are move candidates.
Keep nested support folders intact. Call pinned(root) before any changes.
Static checks cannot see arbitrary dynamic paths or commands stored off-site.
"""
import os
import re
import stat
from collections import defaultdict
from pathlib import Path


def pinned(root):
    """Return project-relative POSIX paths that should stay in their old location."""
    root = Path(root).resolve(strict=True)
    script_ext = {".r", ".rmd", ".qmd", ".py", ".sh", ".bash", ".sbatch",
                  ".slurm", ".ps1", ".job", ".pl", ".cmd", ".bat"}
    scan_ext = script_ext | {".md", ".rst", ".yml", ".yaml", ".toml", ".tex",
                             ".json", ".mk", ".cfg", ".ini", ".rprofile"}
    candidates = defaultdict(set)
    keep = set()

    def linked(info):
        return stat.S_ISLNK(info.st_mode) or getattr(info, "st_file_attributes", 0) & 0x400

    for parent in (root, root / "job", root / "script/analysis"):
        if not parent.is_dir() or linked(parent.lstat()):
            continue
        for path in parent.iterdir():
            rel = path.relative_to(root).as_posix()
            if linked(path.lstat()):
                keep.add(rel)
                continue
            if not path.is_file():
                continue
            ext = path.suffix.lower()
            if parent == root and ext != ".r":
                continue
            if ext in script_ext or (parent == root / "job" and not ext and
                                     "SHA256" not in path.name.upper()):
                candidates[path.name.lower()].add(rel)
            else:
                keep.add(rel)  # preserve manifests, fixtures and configuration

    # A literal basename catches source(file.path(..., 'helper.R')), shell
    # invocations, Python builders, tests, Markdown examples and hash manifests.
    # Avoid matching "test" everywhere in the tree for the old test launcher.
    words = re.compile(r"[\w.-]+")
    spaced = [n for n in candidates if not words.fullmatch(n)]
    modules = {n[:-3]: n for n in candidates if n.endswith(".py")}
    local = re.compile(r"__file__|bash_source|\$ofile\b|--file=|\bslurm_submit_dir\b|"
                       r"dirname[^\n]*\$0|sys[.]frames?\(|getsrcfilename\(")
    skip = {".git", ".rproj.user", "__pycache__", ".venv", "node_modules",
            "r_library", "library", "vendor", "logs", "tmp", "temp", "inventory",
            "output", "outputs", "results", "data", "git_history_backups"}

    # Use cached directory metadata on Windows. Fail closed on access errors.
    def visit(folder, prefix):
        with os.scandir(folder) as entries:
            for entry in entries:
                rel = prefix + entry.name
                ext = os.path.splitext(entry.name)[1].lower()
                lower = entry.name.lower()
                if entry.is_dir(follow_symlinks=False):
                    if lower in skip or (not prefix and lower.startswith(("results_", "simulation_results"))):
                        continue
                    if not linked(entry.stat(follow_symlinks=False)):
                        visit(entry.path, rel + "/")
                    continue
                if ext not in scan_ext and "sha256" not in lower and lower != "makefile" and not (
                        not ext and rel.startswith(("script/", "job/", "workflows/", "experiments/", "recovery/"))):
                    continue
                info = entry.stat(follow_symlinks=False)
                if linked(info) or not stat.S_ISREG(info.st_mode):
                    continue
                with open(entry.path, encoding="utf-8", errors="replace") as stream:
                    text = stream.read().lower().replace("\\", "/")
                if rel in candidates.get(lower, ()) and (local.search(text) or
                                                          "/" in rel and rel.lower() in text):
                    keep.add(rel)
                tokens = set(words.findall(text))
                mentions = candidates.keys() & tokens
                mentions.update(n for n in spaced if n in text)
                if ext == ".py":
                    mentions.update(modules[n] for n in modules.keys() & tokens)
                # launch_simulation_slide constructs the numbered launchers.
                if "run_simulation_slide_batch_" in text:
                    mentions.update(n for n in candidates if n.startswith("run_simulation_slide_batch_"))
                for n in mentions:
                    if n in {"test", "test1"} and not re.search(
                            r"(?:job/|sbatch\s+|bash\s+|[.]\/)" + n + r"\b", text):
                        continue
                    for dest in candidates[n]:
                        if rel == dest:
                            continue
                        # The root has two duplicates with the same basename as
                        # analysis scripts. Explicit references to the latter or
                        # their local test fixtures do not require the root copies.
                        if "/" not in dest and len(candidates[n]) > 1:
                            other = text.replace("script/analysis/" + n, "")
                            if n not in other or rel == "script/analysis/" + dest or (
                                    rel.startswith("script/analysis/tests/") and
                                    "script/analysis" in other and 'source("' + n not in other and
                                    "source('" + n not in other):
                                continue
                        keep.add(dest)
    visit(str(root), "")
    return keep
