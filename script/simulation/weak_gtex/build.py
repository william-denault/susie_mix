"""Build the RCC zip from physical sources, with no data from individual donors."""
from pathlib import Path
from hashlib import sha256
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED
import sys

here = Path(__file__).resolve().parent
root = here.parents[2]
original = root / "script" / "simulation_slider_small_delta"
focused = "--focused" in sys.argv
study = "gtex_pve" if focused else "weak_gtex"
target = root / (study + ".zip")
prefix = study + "/"
sources = {s: here / s for s in (
    "run.R", "worker.R", "design.R", "genotypes.R", "fit.R", "score.R",
    "report.R", "README.md", "tests/test_fit.R", "tests/test_genotypes.R",
    "tests/test_pipeline.R", "tests/test_score.R", "tests/test_report.R")}
sources.update({
    "grid.R": here / ("grid_pve.R" if focused else "grid.R"),
    "fit_models.R": original / "fit_models.R",
    "vendor/susieR_0.14.2.tar.gz": original / "vendor/susieR_0.14.2.tar.gz",
    "run.sh": root / "job/simulation/weak_gtex.sh",
    "purity_plot.R": root / "script/plot/functions/weak_gtex.R",
    "genes_protein_coding.txt": root / "data/genes_protein_coding.txt",
})
if focused:
    sources["README.md"] = here / "FOCUSED.md"
payload = {}
for name,path in sources.items():
    if path.is_symlink() or not path.resolve().is_relative_to(root):
        raise ValueError(path)
    blob = path.read_bytes()
    payload[name] = blob if name.endswith(".gz") else blob.replace(b"\r\n",b"\n")
payload["SHA256SUMS"] = "".join(
    f"{sha256(v).hexdigest()}  {k}\n" for k,v in sorted(payload.items())).encode()
with ZipFile(target, "w") as z:
    for name,data in sorted(payload.items()):
        info = ZipInfo(prefix+name)
        info.create_system = 3
        info.external_attr = (0o100755 if name=="run.sh" else 0o100644) << 16
        z.writestr(info,data,compress_type=ZIP_DEFLATED)
with ZipFile(target) as z:
    assert z.testzip() is None
    assert all(z.read(prefix+name)==blob for name,blob in payload.items())
    if "--test-extract" in sys.argv:
        tmp = root / ("tmp/" + study + "_bundle_test")
        tmp.mkdir(exist_ok=True)
        for entry in z.infolist():
            dest = tmp / entry.filename
            assert dest.resolve().is_relative_to(tmp.resolve())
            dest.parent.mkdir(parents=True,exist_ok=True)
            dest.write_bytes(z.read(entry))
print(target.name, target.stat().st_size, sha256(target.read_bytes()).hexdigest())
