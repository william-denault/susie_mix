"""Build a small reporting add-on. Never package data or modify prior manifests."""
from pathlib import Path
import hashlib
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
REL = HERE.relative_to(ROOT).as_posix()
TARGET = ROOT / "output/slider_enrichment_report_rcc.zip"


def build():
    names = ["job/slider_enrichment_report.sh"]
    names += [f"{REL}/{f}" for f in (
        "report.R", "summaries.R", "lead_difference.R", "figures.R", "profiles.R",
        "overview.R", "index.R", "README.md")]
    files = {name: (ROOT / name).read_text(encoding="utf-8").encode() for name in names}
    manifest = "".join(f"{hashlib.sha256(data).hexdigest()}  {name}\n" for name, data in files.items())
    files[REL + "/SHA256SUMS.txt"] = manifest.encode()
    (HERE / "SHA256SUMS.txt").write_bytes(manifest.encode())
    TARGET.parent.mkdir(exist_ok=True)
    for old in TARGET.parent.glob("slider_*zip"):
        if old == TARGET or not old.name.startswith(("slider_gwas_", "slider_followup_")):
            continue
        with ZipFile(old) as z:
            if set(z.namelist()).intersection(files):
                raise ValueError(f"Overlap with {old.name}")
    with ZipFile(TARGET, "w") as z:
        for name, data in files.items():
            entry = ZipInfo(name, (2026, 12, 20, 0, 0, 0))
            entry.create_system = 3
            entry.external_attr = (0o100755 if name.endswith(".sh") else 0o100644) << 16
            z.writestr(entry, data, compress_type=ZIP_DEFLATED)
    with ZipFile(TARGET) as z:
        for name, data in files.items():
            if z.read(name) != data:
                raise RuntimeError(f"ZIP mismatch for {name}")
    print(TARGET, TARGET.stat().st_size, hashlib.sha256(TARGET.read_bytes()).hexdigest())


if __name__ == "__main__":
    build()
