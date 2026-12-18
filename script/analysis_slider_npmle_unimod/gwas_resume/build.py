"""Make the small recovery ZIP from pinned checksums and public release evidence."""
import argparse
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED
from urllib.parse import urlsplit

import recover

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
REL = HERE.relative_to(ROOT).as_posix()
TARGET = ROOT / "output/slider_gwas_resume_midway3.zip"


def build(offline=False):
    files = {}
    for name in ["job/slider_gwas_resume.sh", f"{REL}/recover.py", f"{REL}/releases.json",
                 f"{REL}/README.md"]:
        files[name] = (ROOT / name).read_text(encoding="utf-8").encode()
    pins = json.loads(files[f"{REL}/releases.json"])
    for trait in ["ad", "platelet_count"]:
        release = pins[trait]
        source = recover.source_for(recover.stats.registry()[trait], release)
        name = Path(urlsplit(source["url"]).path).name
        if (len(release["blocks"]) != (release["bytes"] - 1) // release["block_size"] + 1 or
                not all(len(s) == 64 for s in release["blocks"])):
            raise ValueError("Invalid chunk manifest")
        evidence = [name + "-meta.yaml"]
        if trait == "ad":
            evidence.append("GCST90704646.running.log")
        for file in evidence:
            data = (HERE / "evidence" / file).read_bytes()
            path = f"data/slider_enrichment_coloc/raw/gwas/{trait}/{file}"
            if hashlib.sha256(data).hexdigest() != release["evidence_sha256"][file]:
                raise ValueError(f"Release evidence changed in {file}")
            if file.endswith(".yaml"):
                text = data.decode()
                for expected in [f"data_file_md5sum: {release['metadata_md5']}", f"data_file_name: {name}",
                                 "genome_assembly: GRCh38", "is_harmonised: true"]:
                    if expected not in text:
                        raise ValueError(f"Missing {expected} in {file}")
            else:
                counts = {fields[0]: int(fields[1]) for fields in
                          (row.split("\t") for row in data.decode().splitlines())
                          if len(fields) > 1 and fields[0] in release["hm_code_counts"]}
                if counts != release["hm_code_counts"] or sum(counts.values()) != release["rows"]:
                    raise ValueError("Observed AD counts differ from the EBI report")
            files[path] = data
    files[f"{REL}/SHA256SUMS.txt"] = "".join(
        f"{hashlib.sha256(data).hexdigest()}  {path}\n" for path, data in files.items()
    ).encode()
    for previous in ["slider_gwas_submitted_65386425_code.zip", "slider_followup_gwas_rcc_2026-12-17.zip",
                     "slider_gwas_r_midway3.zip", "slider_gwas_https_midway3.zip"]:
        path = TARGET.parent / previous
        if path.is_file():
            with ZipFile(path) as old:
                if set(old.namelist()) & set(files):
                    raise ValueError(f"Overlap with {path.name}")
    TARGET.parent.mkdir(parents=True, exist_ok=True)
    with ZipFile(TARGET, "w") as archive:
        for name, data in files.items():
            entry = ZipInfo(name, (2026, 12, 18, 0, 0, 0))
            entry.create_system = 3
            entry.external_attr = (0o100755 if name.endswith(".sh") else 0o100644) << 16
            archive.writestr(entry, data, compress_type=ZIP_DEFLATED)
    with ZipFile(TARGET) as archive:
        for name, data in files.items():
            if archive.read(name) != data:
                raise ValueError(f"ZIP verification failed for {name}")
    print(TARGET, TARGET.stat().st_size, hashlib.sha256(TARGET.read_bytes()).hexdigest())
    if offline:
        target = TARGET.with_name("slider_gwas_resume_midway3_offline.zip")
        with ZipFile(target, "w") as archive:
            for name, data in files.items():
                archive.writestr(name, data, compress_type=ZIP_DEFLATED)
            for trait, pin in pins.items():
                name = "data/slider_enrichment_coloc/raw/gwas/" + trait + "/" + Path(urlsplit(pin["url"]).path).name
                recover.check_archive(ROOT / name, pin)
                archive.write(ROOT / name, name)
        with ZipFile(target) as archive:
            bad = archive.testzip()
            if bad:
                raise ValueError(f"Offline ZIP failed for {bad}")
        print(target, target.stat().st_size, recover.stats.io_gwas.checksum(target))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offline", action="store_true", help="Also package the two complete archives")
    build(parser.parse_args().offline)
