#!/usr/bin/env python3
"""Prepare GRCh38 Wang et al. 2024 MPRA tracks for measured variants only."""
import argparse
import csv
from datetime import datetime, timezone
import hashlib
import io
import math
from pathlib import Path
import re
import tempfile
from urllib.request import urlopen


# https://japan-omics.jp/downloads links the authors' MPRA_Wang_et_al_public
# folder. Supplementary Data 1 only lists hits in one or both cell lines.
SOURCE = "https://drive.google.com/uc?export=download&id="
FILES = {
    "readme.txt": ("1bOXc2vpTEGpY3x3xISy_PVTESD39ZobJ",
                   "a0d9cd4caf08a7caedd9b7525b6b3dad81b0f5f0e7c9f1449782db475882b576"),
    "K562.tsv": ("1Avw2tX3y4K1no-rPSCOchKU62dFQXLgy",
                 "73a88aea7aac9c4640185e501e337ff0c6baefc8bf192a6675b6fb10ad6868fe"),
    "HepG2.tsv": ("1kEyuxVWKyp_9EcJrVQw1J5QhZKLrJ7Dm",
                  "0f17d81761fd767f8db64e4b1d35a0332d175a14d69a931770b2a7c06e0ade6e"),
}
# All tested and compatible counts in (total, tier 1, tier 2) order.
CELLS = {"K562": ("Blood", (10285, 202, 396), (10215, 202, 391)),
         "HepG2": ("Liver", (10156, 218, 233), (10088, 218, 233))}
ID = re.compile(r"chr(?:[1-9]|1\d|2[0-2]|X|Y)_[1-9]\d*_([ACGT]+)_([ACGT]+)")
COLUMNS = ["", "pval", "alpha_diff", "idx", "bh_value_001", "bh_value_01", "emvar"]
DERIVED = Path("derived/annotations/mpra")


def table(header, rows, sep=","):
    out = io.StringIO(newline="")
    writer = csv.writer(out, delimiter=sep, lineterminator="\n")
    writer.writerow(header)
    writer.writerows(rows)
    return out.getvalue().encode("utf-8")


def publish(path, data):
    if path.exists():
        if path.read_bytes() != data:
            raise ValueError(f"Refusing to overwrite different file {path}")
        return
    with tempfile.TemporaryDirectory(dir=path.parent) as stage:
        temp = Path(stage) / path.name
        temp.write_bytes(data)
        temp.replace(path)


def fetch(raw, offline):
    inputs = {}
    metadata = []
    for suffix, (token, expected) in FILES.items():
        path = raw / ("MPRA_Wang_et_al_" + suffix)
        url = SOURCE + token
        if path.exists():
            data = path.read_bytes()
        elif offline:
            raise FileNotFoundError(f"Missing offline MPRA source {path}")
        else:
            with urlopen(url, timeout=120) as response:
                if response.status != 200 or not response.geturl().startswith("https://"):
                    raise ValueError(f"Unexpected response for {url}")
                data = response.read(2_000_000)
        if hashlib.sha256(data).hexdigest() != expected:
            raise ValueError(f"Unexpected SHA-256 for {path.name}. Check source release or download.")
        publish(path, data)
        date = datetime.fromtimestamp(path.stat().st_mtime, timezone.utc).isoformat()
        metadata.append([path.name, url, len(data), expected, date])
        inputs[suffix] = data
    receipt = raw / "provenance.csv"
    if not receipt.exists():
        publish(receipt, table(["source", "url", "bytes", "sha256", "file_mtime_utc"], metadata))
    return inputs


def measured(data):
    reader = csv.DictReader(io.StringIO(data.decode("utf8")), delimiter="\t")
    if reader.fieldnames != COLUMNS:
        raise ValueError("Unexpected MPRA table columns")
    tested = {}
    compatible = {}
    audit = []
    for row in reader:
        # Untested oligos and controls can also carry the label 'None'.
        if not row["pval"]:
            continue
        snp, tier = row[""], row["emvar"]
        if (not snp.startswith("chr") or snp in tested or tier not in ("Tier 1", "Tier 2", "None")
                or not 0 <= float(row["pval"]) <= 1 or not math.isfinite(float(row["alpha_diff"]))):
            raise ValueError(f"Invalid or repeated measured MPRA variant: {snp}")
        tested[snp] = tier
        # Retain symbolic and dash-coded alleles in the audit. Matching them
        # to GTEx sequence alleles would require reference-based normalization.
        match = ID.fullmatch(snp)
        if match and match[1] != match[2]:
            compatible[snp + "_b38"] = tier
        audit.append([snp, row["pval"], row["alpha_diff"], tier, int(snp + "_b38" in compatible)])
    return tested, compatible, audit


def counts(records):
    labels = list(records.values())
    return len(labels), labels.count("Tier 1"), labels.count("Tier 2")


def prepare(root, offline=False):
    root = Path(root).resolve()
    raw, out = root / "raw/annotations/mpra", root / DERIVED
    raw.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=True)
    inputs = fetch(raw, offline)
    manifest = []
    hashes = []
    for cell, (tissue, expected_all, expected_matched) in CELLS.items():
        tested, compatible, audit = measured(inputs[cell + ".tsv"])
        if counts(tested) != expected_all or counts(compatible) != expected_matched:
            raise ValueError(f"Unexpected MPRA denominators or tiers for {cell}")
        publish(out / f"{cell}_tested.tsv", table(
            ["variant_hg38", "pval", "alpha_diff", "emvar", "compatible"], audit, "\t"))
        print(f"{cell} measured {len(tested)}, compatible {len(compatible)}, "
              f"published tier 1 and tier 2 labels {expected_matched[1:]}")
        for suffix, hits in (("tier1", {"Tier 1"}), ("tier12", {"Tier 1", "Tier 2"})):
            path = DERIVED / f"{cell}_{suffix}.csv"
            data = table(["snp", "value"], ((k, int(v in hits)) for k, v in compatible.items()))
            publish(root / path, data)
            hashes.append(f"{hashlib.sha256(data).hexdigest()}  {path.as_posix()}\n")
            manifest.append([f"mpra_{cell.lower()}_{suffix}", "variants", path.as_posix(),
                             tissue, "unknown", "GRCh38"])
    header = ["annotation", "format", "path", "tissue", "missing", "build"]
    csv_data = table(header, manifest)
    hashes.append(f"{hashlib.sha256(csv_data).hexdigest()}  mpra_annotations.csv\n")
    publish(out / "SHA256SUMS.txt", "".join(hashes).encode())
    publish(root / "mpra_annotations.csv", csv_data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--offline", action="store_true")
    args = parser.parse_args()
    prepare(args.root, args.offline)
