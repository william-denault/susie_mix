"""Build a deployment from the local case scripts. No RCC access or result writes."""
import hashlib
from pathlib import Path
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

code = Path(__file__).resolve().parent
root = code.parents[1]
runtime = root / "slider_fit_npmle_unimod" / "runtime"
output = root / "output"
output.mkdir(exist_ok=True)
target = output / "slider_cases_rcc_2026-12-14.zip"
patch = output / "slider_cases_fix_rcc_2026-12-14.zip"
files = [code / name for name in (
    "case_pipeline.R", "case_selection.R", "case_panels.R", "multitissue_examples.R",
    "plot_slider_selection.R", "run_cases.sh", "CASE_GUIDE.md")]
dependencies = [runtime / name for name in (
    "slider_em_utils.R", "agreement_plot_functions.R", "scan/scan_core.R", "scan/fit_helpers.R")]

def relative(p):
    return p.relative_to(root).as_posix()

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

manifest = code / "CASE_SHA256SUMS.txt"
manifest.write_bytes("".join(f"{digest(p)}  {relative(p)}\n" for p in files + dependencies).encode())

def package(path, paths):
    with ZipFile(path, "w") as archive:
        for p in paths:
            contents = p.read_bytes()
            if p.suffix == ".sh" and b"\r" in contents:
                raise ValueError("Use LF line endings for run_cases.sh")
            entry = ZipInfo(relative(p), date_time=(2026, 12, 14, 0, 0, 0))
            entry.create_system = 3
            entry.external_attr = (0o100755 if p.suffix == ".sh" else 0o100644) << 16
            archive.writestr(entry, contents, compress_type=ZIP_DEFLATED)
    with ZipFile(path) as archive:
        assert archive.testzip() is None
        for p in paths:
            assert archive.read(relative(p)) == p.read_bytes()
    print(path, digest(path))

package(target, files + [manifest])
previous = output / "slider_cases_rcc_2026-12-13.zip"
if previous.exists():
    with ZipFile(previous) as old:
        changed = [p for p in files if old.read(relative(p)) != p.read_bytes()]
    if {p.name for p in changed} != {"case_selection.R", "CASE_GUIDE.md"}:
        raise ValueError("Unexpected changes relative to the December 13 bundle")
    package(patch, changed + [manifest])
