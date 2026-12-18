#!/usr/bin/env python3
"""Download one frozen GWAS and prepare complete autosomal GRCh38 tables.

Run from the project root using Python >=3.9. Requires only the standard library.
The original bytes and a receipt stay in raw/. A trait becomes visible under
derived/gwas/ only after all chromosomes and their checksums have been written.
"""
import argparse
import collections
import contextlib
import datetime
import hashlib
import http.client
import json
import math
import os
from pathlib import Path
import shutil
import sys
import tempfile
import time
import urllib.parse
import urllib.request
import zipfile

ANALYSIS = Path(__file__).resolve().parent / "gwas_support"
if not ANALYSIS.is_dir():
    ANALYSIS = Path(__file__).resolve().parents[1] / "analysis"
sys.path.insert(0, str(ANALYSIS))
import download_coloc_gwas as io_gwas

CHROMS = tuple(map(str, range(1, 23)))
ALL_AUTOSOMES = io_gwas.Regions([dict(chromosome=c, start=1, end=2**31 - 1) for c in CHROMS])


def registry():
    sources = {}
    for kind in ("gwas", "biomarker"):
        path = ANALYSIS / ("coloc_" + kind + "_sources.json")
        for entry in json.loads(path.read_text(encoding="utf-8"))["sources"]:
            name = entry["trait_id"]
            if name in sources or not name.replace("_", "").isalnum():
                raise ValueError("Invalid or duplicate GWAS ID: " + name)
            sources[name] = entry
    return sources


def rss_eligible(s):
    return s.get("primary_eligible") is True and s["ancestry"] == "EUR"


def timestamp():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


@contextlib.contextmanager
def lock(path):
    # Different older studies may request the same chain concurrently on RCC.
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a+b") as f:
        if os.name == "posix":
            import fcntl
            fcntl.flock(f, fcntl.LOCK_EX)
        yield


def digests(path):
    sha = hashlib.sha256()
    md = hashlib.md5()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            sha.update(block)
            md.update(block)
    return dict(bytes=path.stat().st_size, sha256=sha.hexdigest(), md5=md.hexdigest())


def verify_source(source, path, old=None):
    hashes = digests(path)
    if not hashes["bytes"] or (source.get("md5") and source["md5"].lower() != hashes["md5"]):
        raise ValueError(f"Empty file or release MD5 mismatch: {path}")
    if old and (old["url"] != source["url"] or any(old[k] != v for k, v in hashes.items())):
        raise ValueError(f"Original or receipt changed: {path}")
    return hashes


def fetch(source, tmp):
    request = urllib.request.Request(source["url"], headers={"User-Agent": "SuSiE-Slider-followup/1.0"})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(request, timeout=180) as response, tmp.open("wb") as out:
                if response.status != 200 or not response.geturl().startswith("https://"):
                    raise ValueError(f"Expected a complete HTTPS response for {source['url']}")
                if response.headers.get_content_type() == "text/html":
                    raise ValueError("Received HTML in place of the requested summary statistics")
                shutil.copyfileobj(response, out, length=1024 * 1024)
                length = response.headers.get("Content-Length")
                if length and out.tell() != int(length):
                    raise OSError("Truncated download")
                # Signed redirection URLs may contain short-lived credentials.
                loc = urllib.parse.urlsplit(response.geturl())
                return dict(downloaded_utc=timestamp(), final_url=loc._replace(query="", fragment="").geturl(),
                            last_modified=response.headers.get("Last-Modified"),
                            response_filename=response.headers.get_filename())
        except (OSError, http.client.HTTPException):
            if attempt == 2:
                raise
            time.sleep(2**attempt)


def original(source, folder, supplied=None):
    name = Path(urllib.parse.urlsplit(source["url"]).path).name
    receipt = folder / (name + ".json")
    with lock(folder / (name + ".lock")):
        if receipt.exists():
            old = json.loads(receipt.read_text(encoding="utf-8"))
            path = folder / old["file"]
            if path.parent != folder:
                raise ValueError("Unexpected path in download receipt")
            verify_source(source, path, old)
            if supplied and io_gwas.checksum(supplied) != old["sha256"]:
                raise ValueError("Pre-staged file differs from the frozen original")
            return path, old
        if supplied is None and (source.get("post") or source.get("terms")):
            raise ValueError(f"Obtain the authorized release from {source['source_page']} "
                             "and pass --original /path/to/the/archive. No terms accepted automatically.")
        with tempfile.TemporaryDirectory(dir=folder, prefix=".fetch-") as work:
            tmp = Path(work) / name
            if supplied is None:
                info = fetch(source, tmp)
                if name.isdigit() and info.get("response_filename"):
                    name = info["response_filename"]
            else:
                name = supplied.name
                info = dict(imported_utc=timestamp(), supplied_as=str(supplied.resolve()))
                shutil.copyfile(supplied, tmp)
            if not name or name.startswith(".") or Path(name).name != name or "\\" in name:
                raise ValueError("Invalid release filename")
            path = folder / name
            info.update(verify_source(source, tmp))
            info.update(url=source["url"], file=name)
            if path.exists():
                if io_gwas.checksum(path) != info["sha256"]:
                    raise ValueError(f"Refusing to replace a different original: {path}")
            else:
                tmp.rename(path)
            io_gwas.atomic_json(receipt, info)
            return path, info


def harmonize(source, path, folder, mapper):
    """Stream directly to chromosome files. Do not threshold on association."""
    counts = collections.Counter()
    totals = dict.fromkeys(CHROMS, 0)
    columns = source["columns"]
    with io_gwas.text_file(path, source) as f, contextlib.ExitStack() as stack:
        first = next((line for line in f if line.strip() and not line.startswith("##")), "")
        header = first.lstrip("\ufeff").strip().split()
        if not header or any(header.count(name) != 1 for name in columns.values()):
            raise ValueError(f"Unexpected or ambiguous header in {path}: {header}")
        index = {k: header.index(v) for k, v in columns.items()}
        tabular = first.count("\t") + 1 == len(header)
        outputs = {}
        for c in CHROMS:
            stream = stack.enter_context((folder / f"chr{c}.tsv").open("w", encoding="utf-8", newline=""))
            stream.write("\t".join(io_gwas.FIELDS) + "\n")
            outputs[c] = stream
        for line in f:
            counts["source_rows"] += 1
            values = line.rstrip("\r\n").split("\t") if tabular else line.split()
            if len(values) != len(header):
                counts["malformed"] += 1
                continue
            r = {k: values[i].strip() for k, i in index.items()}
            if source.get("split_coordinate"):
                bits = r["chromosome"].split(":")
                if len(bits) < 2:
                    counts["invalid_coordinate"] += 1
                    continue
                r["chromosome"], r["position"] = bits[:2]
            c = r["chromosome"].removeprefix("chr")
            p = io_gwas.number(r["position"])
            if c not in outputs or not p.is_integer() or p < 1:
                counts["invalid_coordinate_or_non_autosome"] += 1
                continue
            pos = int(p)
            ea, oa = r["effect_allele"].upper(), r["other_allele"].upper()
            if ea not in ("A", "C", "G", "T") or oa not in ("A", "C", "G", "T") or ea == oa:
                counts["not_biallelic_snv"] += 1
                continue
            if mapper is not None:
                hit = mapper.map(c, pos)
                if not hit or hit[0] not in outputs:
                    counts["unmapped_or_ambiguous"] += 1
                    continue
                c, pos, strand = hit
                if strand == "-":
                    ea = ea.translate(io_gwas.COMPLEMENT)
                    oa = oa.translate(io_gwas.COMPLEMENT)
                    counts["reverse_strand"] += 1
            beta, se = io_gwas.number(r["beta"]), io_gwas.number(r["se"])
            if not math.isfinite(beta) or not math.isfinite(se) or se <= 0:
                counts["invalid_effect"] += 1
                continue
            n = (io_gwas.number(r["n"]) * source.get("n_multiplier", 1)
                 if "n" in r else io_gwas.number(source.get("n_fallback")))
            if not math.isfinite(n) or n <= 2:
                counts["invalid_sample_size"] += 1
                continue
            pval = io_gwas.number(r.get("p"))
            eaf = io_gwas.number(r.get("eaf"))
            info = io_gwas.number(r.get("info"))
            if math.isfinite(eaf) and not 0 <= eaf <= 1:
                counts["invalid_eaf"] += 1
                continue
            row = (c, pos, ea, oa, beta, se, pval if 0 <= pval <= 1 else "NA", n,
                   eaf if math.isfinite(eaf) else "NA", "NA", info if math.isfinite(info) else "NA")
            outputs[c].write("\t".join(map(str, row)) + "\n")
            totals[c] += 1
    return dict(counts=counts, rows_by_chr=totals, header=header)


def prepare(root, source, supplied=None, chain=None, download_only=False):
    trait = source["trait_id"]
    if not rss_eligible(source):
        raise ValueError(f"{trait} is ineligible for EUR SuSiE RSS. {source.get('primary_reason', '')}")
    path, receipt = original(source, root / "raw/gwas" / trait, supplied)
    chain_receipt = None
    if source["build"] != "GRCh38":
        build = {"GRCh36": "hg18", "GRCh37": "hg19"}[source["build"]]
        url = f"https://hgdownload.soe.ucsc.edu/goldenPath/{build}/liftOver/{build}ToHg38.over.chain.gz"
        chain, chain_receipt = original(dict(url=url), root / "raw/chains", chain)
    elif chain:
        raise ValueError("Source is already GRCh38")
    if download_only:
        return path
    settings = dict(source=source, build="GRCh38", original=receipt, chain=chain_receipt,
                    code_sha256=io_gwas.checksum(__file__), helper_sha256=io_gwas.checksum(io_gwas.__file__))
    dest = root / "derived/gwas" / trait
    with lock(dest.parent / (trait + ".lock")):
        if dest.exists():
            metadata = dest / "metadata.json"
            if (dest / "READY").read_text().strip() != io_gwas.checksum(metadata):
                raise ValueError(f"Metadata checksum mismatch: {dest}")
            old = json.loads(metadata.read_text(encoding="utf-8"))
            if old["settings"] != settings:
                raise ValueError(f"Inputs changed. Use a new root to preserve {dest}")
            for c in CHROMS:
                if io_gwas.checksum(dest / f"chr{c}.tsv") != old["sha256_by_chr"][c]:
                    raise ValueError(f"Changed chromosome output: {trait} chr{c}")
            return dest
        with tempfile.TemporaryDirectory(dir=dest.parent, prefix=trait + ".stage-") as stage:
            out = Path(stage) / trait
            out.mkdir()
            mapper = io_gwas.ChainMap(chain, ALL_AUTOSOMES) if chain else None
            result = harmonize(source, path, out, mapper)
            if not all(result["rows_by_chr"].values()):
                raise ValueError(f"Expected usable variants on all autosomes: {result['rows_by_chr']}")
            hashes = {c: io_gwas.checksum(out / f"chr{c}.tsv") for c in CHROMS}
            result.update(settings=settings, sha256_by_chr=hashes, prepared_utc=timestamp())
            io_gwas.atomic_json(out / "metadata.json", result)
            (out / "READY").write_text(io_gwas.checksum(out / "metadata.json") + "\n", encoding="ascii")
            out.rename(dest)
            print(trait, dict(result["counts"]), result["rows_by_chr"], flush=True)
    return dest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path)
    parser.add_argument("--trait")
    parser.add_argument("--list", action="store_true", help="Print automatically downloadable EUR RSS IDs")
    parser.add_argument("--original", type=Path, help="Copy an existing original instead of downloading it")
    parser.add_argument("--chain", type=Path, help="Copy a local UCSC chain for an older build")
    parser.add_argument("--download-only", action="store_true", help="Stage the raw release and any chain")
    args = parser.parse_args()
    sources = registry()
    if args.list:
        for name, source in sources.items():
            if rss_eligible(source) and not (source.get("post") or source.get("terms")):
                print(name)
        return
    if not args.root or args.trait not in sources:
        parser.error("Use --root DIR --trait ID, or --list to print supported IDs")
    try:
        print(prepare(args.root.resolve(), sources[args.trait], args.original, args.chain, args.download_only))
    except (OSError, ValueError, EOFError, http.client.HTTPException, zipfile.BadZipFile) as e:
        parser.exit(1, f"{args.trait}: {e}\n")


if __name__ == "__main__":
    main()
