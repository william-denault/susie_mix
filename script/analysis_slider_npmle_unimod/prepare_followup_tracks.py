#!/usr/bin/env python3
"""Prepare three public hg38 interval annotations for the Slider follow-up."""

import argparse
import csv
from datetime import datetime, timezone
import gzip
import hashlib
import io
from pathlib import Path
import re
import tempfile
from urllib.request import urlopen


PROJECT = Path(__file__).resolve().parents[2]
DATA_DIR = Path("data/slider_enrichment_coloc")
RAW = Path("raw/annotations/ucsc_hg38")
DERIVED = Path("derived/annotations/ucsc_hg38")
DATABASE = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/"
TRACKS = {
    "segmental_duplication": "genomicSuperDups",
    "dnase_cluster_pooled": "wgEncodeRegDnaseClustered",
    "phastcons_100way_element": "phastConsElements100way",
}
CHROM = re.compile(rb"chr[A-Za-z0-9._-]+")


def download(url, path):
    digest = hashlib.sha256()
    with urlopen(url, timeout=120) as response, path.open("xb") as target:
        if not response.geturl().startswith("https://") or response.status != 200:
            raise ValueError(f"Unexpected response for {url}")
        while True:
            block = response.read(1024 * 1024)
            if not block:
                break
            target.write(block)
            digest.update(block)
        size = response.headers.get("Content-Length")
        if size is not None and target.tell() != int(size):
            raise ValueError(f"Incomplete download from {url}")
        return dict(url=url, resolved_url=response.geturl(),
                    fetched_utc=datetime.now(timezone.utc).isoformat(),
                    last_modified=response.headers.get("Last-Modified", ""),
                    source=path.name, source_bytes=target.tell(), source_sha256=digest.hexdigest())


def extract_bed(source, bed):
    """Keep zero-based half-open chrom/start/end, allowing a UCSC bin column."""
    digest = hashlib.sha256()
    prefix = None
    count = 0
    with gzip.open(source, "rb") as raw, bed.open("xb") as out:
        for count, line in enumerate(raw, 1):
            fields = line.rstrip(b"\r\n").split(b"\t", 4)
            offset = int(fields[0].isdigit())
            if prefix is None:
                prefix = offset
            if offset != prefix or len(fields) < offset + 3:
                raise ValueError(f"{source.name}:{count}: inconsistent BED columns")
            chrom, start, end = fields[offset:offset + 3]
            if (not CHROM.fullmatch(chrom) or not start.isdigit() or not end.isdigit()
                    or not int(start) < int(end) <= 2**31 - 1):
                raise ValueError(f"{source.name}:{count}: invalid BED coordinates")
            row = b"\t".join((chrom, start, end)) + b"\n"
            out.write(row)
            digest.update(row)
    if not count:
        raise ValueError(f"Empty track: {source.name}")
    return dict(bed=bed.name, bed_sha256=digest.hexdigest(), intervals=count, bin_prefix=prefix)


def csv_bytes(rows):
    out = io.StringIO(newline="")
    writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return out.getvalue().encode("utf-8")


def annotation_manifest():
    return csv_bytes([dict(annotation=annotation, format="bed",
                           path=(DERIVED / (table + ".bed")).as_posix(),
                           tissue="*", missing="zero", build="GRCh38")
                      for annotation, table in TRACKS.items()])


def checksums(prefix, hashes):
    return "".join(f"{digest}  {(prefix / name).as_posix()}\n"
                   for name, digest in hashes.items()).encode("utf-8")


def prepare(input_dir):
    input_dir = Path(input_dir).resolve()
    input_dir.mkdir(parents=True, exist_ok=True)
    targets = [RAW, DERIVED, Path("TRACK_SHA256SUMS.txt"), Path("annotations.csv")]
    for name in targets:
        path = input_dir / name
        if path.exists() or path.is_symlink():
            raise FileExistsError(f"Keeping existing {path}. Choose a fresh input directory.")

    # Use project-relative names for sha256sum -c from the RCC project root.
    # Custom data directories outside this project keep absolute paths.
    try:
        prefix = input_dir.relative_to(PROJECT)
    except ValueError:
        prefix = input_dir
    provenance, hashes = [], {}
    with tempfile.TemporaryDirectory(dir=input_dir) as staging:
        stage = Path(staging)
        (stage / RAW).mkdir(parents=True)
        (stage / DERIVED).mkdir(parents=True)
        for annotation, table in TRACKS.items():
            source = stage / RAW / (table + ".txt.gz")
            bed = stage / DERIVED / (table + ".bed")
            print(f"Preparing {source.name}", flush=True)
            info = download(DATABASE + source.name, source)
            info.update(extract_bed(source, bed))
            provenance.append(dict(annotation=annotation, build="GRCh38", **info))
            hashes[RAW / source.name] = info["source_sha256"]
            hashes[DERIVED / bed.name] = info["bed_sha256"]
        for name, data in ((RAW / "provenance.csv", csv_bytes(provenance)),
                           (Path("annotations.csv"), annotation_manifest())):
            (stage / name).write_bytes(data)
            hashes[name] = hashlib.sha256(data).hexdigest()
        (stage / "TRACK_SHA256SUMS.txt").write_bytes(checksums(prefix, hashes))
        # Leave existing GWAS/LD directories intact. Publish the manifest last.
        for name in targets:
            (input_dir / name).parent.mkdir(parents=True, exist_ok=True)
            (stage / name).rename(input_dir / name)
    return input_dir / "annotations.csv"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_dir", type=Path, nargs="?", default=PROJECT / DATA_DIR,
                        help=f"data directory (default: {DATA_DIR.as_posix()})")
    try:
        print(prepare(parser.parse_args().input_dir))
    except (OSError, ValueError, EOFError) as error:
        parser.exit(1, f"Cannot prepare annotations. {error}\n")
