"""Build the offline RCC release from the susie_mix project root."""

import argparse
import csv
import gzip
import hashlib
import io
from pathlib import Path
import re
import zipfile


SRC = Path("script/analysis/credible_sets/tissue_dnase")
REFERENCE = Path("enrichment/comparison/lead_dnase_65958480_02")
TRACKS = Path("enrichment/comparison/tissue_dnase_inputs_01/tracks")
SCRIPTS = (
    "inputs.R", "estimates.R", "test_inputs.R", "scores.R", "preview.R",
    "run.R", "report.R", "pack.py", "encode.py", "test.R", "README.md",
)
TRACK_METADATA = ("manifest.csv", "sources.csv", "searches.csv", "candidate_audit.csv")
PREFIX = "tissue_dnase/"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read(path):
    if path.resolve(strict=True) != path.absolute() or not path.is_file():
        raise ValueError(f"Expected a regular project file at {path}")
    data = path.read_bytes()
    if not data:
        raise ValueError(f"Empty file at {path}")
    return data


def load_tracks(folder):
    files = {name: read(folder / name) for name in TRACK_METADATA}
    rows = list(csv.DictReader(io.StringIO(files["manifest.csv"].decode("utf-8-sig"))))
    if len(rows) != 27 or len({r["tissue"] for r in rows}) != 27:
        raise ValueError("Expected 27 distinct GTEx tissues in the manifest")
    for row in rows:
        name = row["path"]
        if row["status"] != "ok" and not name:
            continue
        if (row["status"] != "ok" or name in files
                or not re.fullmatch(r"[a-z_]+\.bed\.gz", name)):
            raise ValueError(f"Unexpected track for {row['tissue']}: {name}")
        data = read(folder / name)
        bed = gzip.decompress(data)
        if (digest(data) != row["sha256"] or digest(bed) != row["bed3_sha256"]
                or bed.count(b"\n") != int(row["intervals"])):
            raise ValueError(f"Track differs from the manifest: {name}")
        files[name] = data
    if len(files) != len(TRACK_METADATA) + 22:
        raise ValueError("Expected 22 tissue DNase tracks")
    return {"tracks/" + name: data for name, data in files.items()}


def collect():
    code = {name: SRC / name for name in SCRIPTS}
    code["slider_reader.R"] = Path("script/enrichment/mix18/slider_reader.R")
    code["run.sh"] = Path("job/enrichment/tissue_dnase.sh")
    code["dnase_switches.R"] = Path("script/plot/functions/dnase_switches.R")
    files = {}
    for name, path in code.items():
        text = read(path).decode("utf-8-sig")
        files[name] = text.replace("\r\n", "\n").replace("\r", "\n").encode("utf-8")
    files["changed.csv"] = read(REFERENCE / "changed.csv")
    files["reference_mass.csv"] = read(REFERENCE / "mass.csv")
    files["reference_lead.csv"] = read(REFERENCE / "summary.csv")
    files.update(load_tracks(TRACKS))
    return files


def make_zip(files):
    members = {PREFIX + name: data for name, data in files.items()}
    checksums = "".join(f"{digest(members[k])}  {k}\n" for k in sorted(members))
    members[PREFIX + "SHA256SUMS"] = checksums.encode("ascii")
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as archive:
        for name in sorted(members):
            info = zipfile.ZipInfo(name, (2026, 12, 28, 0, 0, 0))
            info.create_system = 3
            info.external_attr = (0o100755 if name.endswith(".sh") else 0o100644) << 16
            if not name.endswith(".gz"):
                info.compress_type = zipfile.ZIP_DEFLATED
            archive.writestr(info, members[name])
    with zipfile.ZipFile(buf) as archive:
        if archive.namelist() != sorted(members):
            raise ValueError("Incorrect RCC release contents")
        for name, data in members.items():
            if digest(archive.read(name)) != digest(data):
                raise ValueError(f"Failed ZIP verification for {name}")
    return buf.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", nargs="?", type=Path, default=Path("tissue_dnase.zip"))
    dest = parser.parse_args().output
    files = collect()
    data = make_zip(files)
    with dest.open("xb") as fh:
        fh.write(data)
    if digest(dest.read_bytes()) != digest(data):
        raise ValueError(f"Failed readback for {dest}")
    print(f"{dest}  {len(files)} files plus SHA256SUMS  {len(data):,} bytes")
    print(f"SHA256  {digest(data)}")


if __name__ == "__main__":
    main()
