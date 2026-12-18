"""Package original MPRA inputs and a separate, checksum-protected Midway3 job."""
import csv
import hashlib
import io
from pathlib import Path
import sys
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
REL = HERE.relative_to(ROOT).as_posix()
RAW = Path("raw/annotations/mpra")
DEST = ROOT / "output/slider_gwas_https_midway3.zip"
sys.path.insert(0, str(HERE.parent))
import prepare_mpra as mpra


def build():
    files = {}
    for name in ["job/slider_gwas_https.sh", f"{REL}/check.py", f"{REL}/README.md"]:
        files[name] = (ROOT / name).read_text(encoding="utf-8").encode()
    directory = ROOT / "output/slider_mpra_check" / RAW
    receipt = (directory / "provenance.csv").read_bytes()
    rows = list(csv.DictReader(io.StringIO(receipt.decode())))
    sources = {row["source"]: row for row in rows}
    if len(rows) != len(mpra.FILES):
        raise ValueError("Unexpected MPRA provenance records")
    prefix = "data/slider_enrichment_coloc/" + RAW.as_posix() + "/"
    for suffix, (token, expected) in mpra.FILES.items():
        name = "MPRA_Wang_et_al_" + suffix
        data = (directory / name).read_bytes()
        row = sources[name]
        if (hashlib.sha256(data).hexdigest() != expected or row["sha256"] != expected or
                row["url"] != mpra.SOURCE + token or int(row["bytes"]) != len(data)):
            raise ValueError(f"MPRA source or provenance mismatch in {name}")
        files[prefix + name] = data
    files[prefix + "provenance.csv"] = receipt
    files[f"{REL}/SHA256SUMS.txt"] = "".join(
        f"{hashlib.sha256(data).hexdigest()}  {name}\n" for name, data in files.items()
    ).encode()
    for release in ["slider_gwas_submitted_65386425_code.zip", "slider_followup_gwas_rcc_2026-12-17.zip",
                    "slider_gwas_r_midway3.zip"]:
        old = DEST.parent / release
        if old.is_file():
            with ZipFile(old) as archive:
                if set(archive.namelist()).intersection(files):
                    raise ValueError(f"Recovery would replace files in {release}")
    with ZipFile(DEST, "w") as archive:
        for name, data in files.items():
            entry = ZipInfo(name, (2026, 12, 18, 0, 0, 0))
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
