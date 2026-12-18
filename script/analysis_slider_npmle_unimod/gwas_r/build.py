"""Build the additive Midway3 R setup ZIP from this project's verified source archives."""
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
REL = HERE.relative_to(ROOT).as_posix()
CRAN = ROOT / "script/informed_em/midway3_packages/source"
SUSIE = ROOT / "recovery/slider_package_restore_v2_2026-11-16/source"
DEST = ROOT / "output/slider_gwas_r_midway3.zip"


def build():
    files = {}
    for name in ["job/slider_gwas_r.sh", f"{REL}/check.R", f"{REL}/README.md"]:
        files[name] = (ROOT / name).read_text(encoding="utf-8").encode()
    packages = {p["package"]: p for p in json.loads((CRAN / "CRAN_SOURCES.json").read_text())}
    order = ["cpp11", "cpp11armadillo", "RcppGSL", "RcppZiggurat", "matrixStats", "data.table"]
    items = [packages[p] for p in order]
    source = json.loads((SUSIE / "PROVENANCE.json").read_text())
    items.append(dict(package="susieR", version="0.16.6", file="susieR_0.16.6.tar.gz",
                      sha256=source["bundled_source_sha256"], provenance=source))
    for item in items:
        path = (SUSIE if item["package"] == "susieR" else CRAN) / item["file"]
        data = path.read_bytes()
        if hashlib.sha256(data).hexdigest() != item["sha256"]:
            raise ValueError(f"Source checksum mismatch for {path.name}")
        files[f"{REL}/source/{path.name}"] = data
    files[f"{REL}/sources.json"] = (json.dumps(items, indent=2) + "\n").encode()
    files[f"{REL}/install_order.txt"] = "".join(p["file"] + "\n" for p in items).encode()
    files[f"{REL}/SHA256SUMS.txt"] = "".join(
        f"{hashlib.sha256(data).hexdigest()}  {name}\n" for name, data in files.items()
    ).encode()
    for release in ["slider_gwas_submitted_65386425_code.zip", "slider_followup_gwas_rcc_2026-12-17.zip"]:
        old = DEST.parent / release
        if old.is_file():
            with ZipFile(old) as archive:
                if set(archive.namelist()).intersection(files):
                    raise ValueError(f"Setup would replace files in {release}")
    DEST.parent.mkdir(parents=True, exist_ok=True)
    with ZipFile(DEST, "w") as archive:
        for name, data in files.items():
            entry = ZipInfo(name, (2026, 12, 17, 0, 0, 0))
            entry.create_system = 3
            entry.external_attr = (0o100755 if name.endswith(".sh") else 0o100644) << 16
            archive.writestr(entry, data, compress_type=ZIP_DEFLATED)
    with ZipFile(DEST) as archive:
        for name, data in files.items():
            if archive.read(name) != data:
                raise ValueError(f"ZIP verification failed for {name}")
    print(DEST, DEST.stat().st_size, hashlib.sha256(DEST.read_bytes()).hexdigest())


if __name__ == "__main__":
    build()
