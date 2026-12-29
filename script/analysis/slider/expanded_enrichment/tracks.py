"""Stage checksum-pinned GRCh38 tracks without changing the previous run."""
import argparse
import collections
import csv
import gzip
import json
import math
import os
import pathlib
import sys
import tempfile
import time
import urllib.request

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "engine"))
from download_coloc_gwas import ChainMap, Regions, COMPLEMENT, checksum

DATA = pathlib.Path("data/slider_enrichment_coloc")
RAW = DATA / "raw"
ENCODE = HERE / "encode_v4.json"
META = RAW / "annotations/mpra/zenodo_15297965/mpra_meta.txt.gz"
CHAIN = RAW / "chains/hg19ToHg38.over.chain.gz"
AUTO = {str(i) for i in range(1, 23)}
FIELDS = ("annotation", "tissue", "format", "path", "missing", "build")


def publish(temp, target):
    if target.exists():
        if checksum(temp) != checksum(target):
            raise ValueError(f"Different existing input {target}. Choose a new EXP_RUN.")
        return
    os.replace(temp, target)


def table(path, rows):
    rows = list(rows)
    if not rows:
        raise ValueError(f"Empty table {path}")
    with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
        temp = pathlib.Path(tmp) / path.name
        with temp.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        publish(temp, path)


def manifest(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            r = {field: row[field] for field in FIELDS}
            p = (path.parent / r["path"]).resolve(strict=True)
            if r["build"] != "GRCh38" or not p.is_file() or p.stat().st_size == 0:
                raise ValueError(f"Bad annotation file {p}")
            r["path"] = str(p)
            yield r


def track(label, tissue, path, fmt="bed"):
    return dict(annotation=label, tissue=tissue, format=fmt, path=str(path.resolve()),
                missing="zero" if fmt == "bed" else "unknown", build="GRCh38")


def siraj(dest):
    """Preserve GTEx arm, exact alleles and measured negatives for the pilot comparison."""
    if (checksum(META) != "7299f3d67e955ef526a26f20ac93477f247d027e2c117cdda81c81b7c7cb15c9" or
            checksum(CHAIN, "md5") != "b98bdc3f4942e6b0f8b55fd830edc206"):
        raise ValueError("Unexpected MPRA summary or liftover chain")
    lift = ChainMap(CHAIN, Regions([dict(chromosome=i, start=1, end=300000000) for i in AUTO]))
    mapped, seen = {}, set()
    counts = collections.Counter()
    with gzip.open(META, "rt") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["cohort"] != "GTEx":
                continue
            key = row["variant"]
            if key in seen:
                raise ValueError(f"Duplicate GTEx-arm variant {key}")
            seen.add(key)
            chrom, position, ref, alt = key.split(":")
            if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT":
                counts["non_snv"] += 1
                continue
            pos = lift.map(chrom.removeprefix("chr"), int(position))
            if not pos or pos[0] not in AUTO:
                counts["unmapped_nonunique_or_nonauto"] += 1
                continue
            chrom, position, strand = pos
            if strand == "-":
                ref, alt = (ref + alt).translate(COMPLEMENT)
            snp = f"chr{chrom}_{position}_{ref}_{alt}_b38"
            if snp in mapped or ref == alt or row["emVar_meta"] not in ("TRUE", "FALSE"):
                raise ValueError(f"Invalid mapped assay key or flag {snp}")
            skew = abs(float(row["log2Skew_meta"]))
            if not math.isfinite(skew):
                raise ValueError(f"Nonfinite assay effect at {snp}")
            mapped[snp] = (int(row["emVar_meta"] == "TRUE"), skew)
    if len(seen) != 148805 or len(mapped) != 134772:
        raise ValueError(f"Unexpected assay denominators {len(seen)} and {len(mapped)}")
    table(dest / "siraj_audit.csv", [dict(gtex=len(seen), retained=len(mapped), **counts)])
    for i, name in enumerate(("siraj_emvar", "siraj_abs_log2skew")):
        path = dest / f"{name}.csv"
        table(path, (dict(snp=s, value=v[i]) for s, v in mapped.items()))
        yield track(name, "*", path, "variants")


def fetch(row, cache):
    """Store original bytes under ENCODE accessions. Never overwrite a conflicting original."""
    cache.mkdir(parents=True, exist_ok=True)
    path = cache / (row["accession"] + ".bed.gz")

    def valid(p):
        return p.stat().st_size == row["bytes"] and checksum(p, "md5") == row["md5"]

    if path.exists():
        if not valid(path):
            raise ValueError(f"Unexpected existing ENCODE file {path}. Check against accession {row['accession']}.")
        return path
    for attempt in range(4):
        try:
            with tempfile.TemporaryDirectory(dir=cache) as tmp:
                part = pathlib.Path(tmp) / path.name
                req = urllib.request.Request(row["url"], headers={"User-Agent": "GTEx-Slider/1.0"})
                with urllib.request.urlopen(req, timeout=120) as response, part.open("xb") as handle:
                    if response.status != 200 or not response.geturl().startswith("https://"):
                        raise IOError(f"Unexpected ENCODE download status {response.status}")
                    for block in iter(lambda: response.read(1024**2), b""):
                        handle.write(block)
                if not valid(part):
                    raise IOError("Incomplete or changed ENCODE file")
                publish(part, path)
                return path
        except (OSError, EOFError, ValueError) as ex:
            print(f"{path.name} attempt {attempt+1}: {ex}", flush=True)
            if attempt == 3:
                raise
            time.sleep(5 * 2**attempt)


def encode_tracks(row, source, dest):
    """Only call PLS and enhancer subclasses for fully profiled biosamples."""
    n = row["assays"]
    outputs = {4: ["accessible", "promoter", "distal", "proximal"],
               3: ["partial_accessible"], 2: ["partial_h3k27ac"]}[n]
    counts = collections.Counter()
    with tempfile.TemporaryDirectory(dir=dest) as tmp:
        paths = [pathlib.Path(tmp)/(row["accession"]+"_"+label+".bed") for label in outputs]
        handles = [p.open("wb") for p in paths]
        try:
            with gzip.open(source, "rb") as f:
                for line in f:
                    fields = line.rstrip(b"\r\n").split(b"\t")
                    if len(fields) != 11 or not fields[1].isdigit() or not fields[2].isdigit():
                        raise ValueError(f"Unexpected ENCODE bed9+2 record in {source}")
                    if not fields[0].startswith(b"chr") or fields[0][3:].decode() not in AUTO:
                        continue
                    cls = fields[9].decode()
                    counts[cls] += 1
                    if n == 4 and fields[10] != b"All-data/Full-classification":
                        raise ValueError(f"Incomplete classification {source}")
                    if n == 2:
                        marks = cls.split(",")
                        if not set(marks) <= {"High-H3K4me3", "High-H3K27ac", "Unclassified"}:
                            raise ValueError(f"Unexpected partial histone label {cls}")
                        if "High-H3K27ac" not in marks:
                            continue
                    elif cls == "Low-DNase":
                        continue
                    elif cls not in ("PLS","pELS","dELS","CA-only","CA-H3K4me3","CA-CTCF"):
                        raise ValueError(f"Unexpected accessibility label {cls} in {source}")
                    bed = b"\t".join(fields[:3])+b"\n"
                    handles[0].write(bed)
                    if n == 4 and cls in ("PLS", "dELS", "pELS"):
                        handles[{"PLS": 1, "dELS": 2, "pELS": 3}[cls]].write(bed)
        finally:
            for f in handles:
                f.close()
        annotations = []
        for p, label in zip(paths, outputs):
            if p.stat().st_size == 0:
                raise ValueError(f"No classified records in {p}")
            target = dest / p.name
            publish(p, target)
            annotations.append(track("encode_"+label, row["tissue"], target))
    return annotations, counts


def encode_panel(dest, cache, sources):
    audit, controls, tracks = [], [], []
    for row in sources:
        print("Preparing", row["annotation"], row["accession"], row["biosample"], flush=True)
        path = fetch(row, cache)
        ann, counts = encode_tracks(row, path, dest)
        if row["assays"] == 4:
            controls.append(ann[0])
        tracks.extend(ann)
        audit.extend(dict(**row, label=c, records=n) for c, n in sorted(counts.items()))
    # Prespecified cyclic shift across the fully classified tissue names.
    controls.sort(key=lambda r: r["tissue"])
    mapping = []
    for i, target in enumerate(controls):
        source = controls[(i+len(controls)//2) % len(controls)]
        tracks.append(dict(source, tissue=target["tissue"], annotation="encode_mismatched"))
        mapping.append(dict(tissue=target["tissue"], control=source["tissue"]))
    table(dest / "encode_classes.csv", audit)
    table(dest / "mismatched_tissues.csv", mapping)
    return tracks


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("input", type=pathlib.Path)
    ap.add_argument("--encode", type=int, choices=[0, 1], default=1)
    ap.add_argument("--eqtl", type=int, choices=[0, 1], default=1)
    ap.add_argument("--download-only", action="store_true")
    args = ap.parse_args()
    cache = RAW / "annotations/encode_ccre_v4"
    sources = json.loads(ENCODE.read_text())
    if args.download_only:
        for r in sources:
            print("Verifying", r["accession"], flush=True)
            fetch(r, cache)
        return
    dest = args.input.resolve()
    dest.mkdir(exist_ok=True, parents=True)
    rows = list(manifest(DATA/"annotations.csv"))
    if not {"segmental_duplication","phastcons_100way_element","dnase_cluster_pooled"} <= {r["annotation"] for r in rows}:
        raise ValueError("Missing starter UCSC tracks in data/slider_enrichment_coloc")
    if (DATA/"mpra_annotations.csv").is_file():
        rows.extend(manifest(DATA/"mpra_annotations.csv"))
    rows.extend(siraj(dest))
    if args.encode:
        rows.extend(encode_panel(dest, cache, sources))
    if args.eqtl:
        new = list(manifest(dest/"extra_annotations.csv"))
        if not new or any(r["missing"] != "unknown" for r in new):
            raise ValueError("Missing or invalid external eQTL measurements")
        rows.extend(new)
    table(dest/"annotations.csv", rows)
    print("Prepared", len(rows), "annotation records under", dest)


if __name__ == "__main__":
    main()
