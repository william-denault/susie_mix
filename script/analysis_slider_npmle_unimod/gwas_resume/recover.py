"""Fetch two verified EBI archives by byte range. Reuse the original GWAS parser."""
import argparse
import hashlib
import http.client
import json
import os
from pathlib import Path
import sys
import time
from urllib.parse import urlsplit
from urllib.request import Request, urlopen

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import prepare_gwas_stats as stats
import prepare_gwas_ld as ld


def read_block(url, start, end, total, expected):
    if not url.startswith("https://ftp.ebi.ac.uk/pub/databases/gwas/"):
        raise ValueError("Unexpected GWAS source")
    req = Request(url, headers={"Range": f"bytes={start}-{end}", "Accept-Encoding": "identity",
                                "User-Agent": "SuSiE-Slider-followup/1.0"})
    with urlopen(req, timeout=180) as response:
        if response.status != 206 or urlsplit(response.geturl()).scheme != "https":
            raise ValueError(f"Expected an HTTPS range response. Got HTTP {response.status}")
        if response.headers.get("Content-Range") != f"bytes {start}-{end}/{total}":
            raise ValueError(f"Unexpected Content-Range {response.headers.get('Content-Range')!r}")
        data = response.read(end - start + 2)
    if len(data) != end - start + 1:
        raise OSError(f"Short or oversized block at byte {start} ({len(data)} bytes)")
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"SHA-256 differs from the verified release at byte {start}")
    return data


def verified_block(release, i):
    start = i * release["block_size"]
    end = min(start + release["block_size"], release["bytes"]) - 1
    for attempt in range(1, 9):
        try:
            return read_block(release["url"], start, end, release["bytes"], release["blocks"][i])
        except (OSError, http.client.HTTPException, ValueError) as error:
            print(f"Block {i+1} attempt {attempt} failed. {error}", flush=True)
            if attempt == 8:
                raise
            time.sleep(min(60, 2 ** attempt))


def check_archive(path, release):
    hashes = stats.digests(path)
    for key in ("bytes", "md5", "sha256"):
        if hashes[key] != release[key]:
            raise ValueError(f"Refusing {path}. Expected {key}={release[key]}, got {hashes[key]}")
    return hashes


def resume(path, release):
    """Only publish complete archives. Recheck each block saved by a previous job."""
    block, total = release["block_size"], release["bytes"]
    count = len(release["blocks"])
    if block <= 0 or total <= 0 or count != (total + block - 1) // block:
        raise ValueError("Inconsistent block manifest")
    part = path.with_name("." + path.name + "." + release["sha256"][:16] + ".part")
    reused = 0
    with part.open("r+b" if part.exists() else "x+b") as output:
        if part.stat().st_size > total:
            raise ValueError(f"Unexpected oversized partial {part}")
        for i, expected in enumerate(release["blocks"]):
            start = i * block
            size = min(total - start, block)
            output.seek(start)
            data = output.read(size)
            if len(data) == size and hashlib.sha256(data).hexdigest() == expected:
                reused += 1
            else:
                data = verified_block(release, i)
                output.seek(start)
                output.write(data)
                output.flush()
            if (i + 1) % 5 == 0 or i + 1 == count or i == 0:
                print(f"{path.name} verified {i+1}/{count} blocks ({reused} reused)", flush=True)
        os.fsync(output.fileno())
    check_archive(part, release)
    if path.exists():
        raise FileExistsError(f"Original appeared during transfer. Preserving {path}")
    part.rename(path)


def source_for(source, release):
    if (source["trait_id"] != release["trait"] or source["url"] != release["url"] or
            source["md5"] != release["metadata_md5"] or source["build"] != "GRCh38" or
            source.get("terms") or source.get("post") or not stats.rss_eligible(source)):
        raise ValueError("GWAS registry differs from the reference release")
    if release["md5"] == source["md5"]:
        return source
    # An updated release must be explicitly identified by the pinned manifest.
    if (source["trait_id"] != "ad" or not release.get("harmonisation_report") or
            release["sha256"] != "ec511ae46dd06ad67fe65fd936cbe7a1b079b2199cdbeed5ee87ed5330456241" or
            release["md5"] != "3cff41be64609381198e5a4ef9bf90c8" or
            sum(release["hm_code_counts"].values()) != 19942821):
        raise ValueError("Unapproved change to a release digest")
    return dict(source, md5=release["md5"], registry_md5=source["md5"],
                release_sha256=release["sha256"], release_report=release["harmonisation_report"],
                verified_on=release["checked_on"])


def stage(root, source, release):
    folder = root / "raw/gwas" / source["trait_id"]
    name = Path(urlsplit(source["url"]).path).name
    path = folder / name
    receipt = folder / (name + ".json")
    with stats.lock(folder / (name + ".lock")):
        if receipt.exists() and not path.is_file():
            raise ValueError(f"Missing original associated with {receipt}")
        if not path.exists():
            resume(path, release)
        hashes = check_archive(path, release)
        if receipt.exists():
            old = json.loads(receipt.read_text(encoding="utf-8"))
            if (old.get("file") != name or old.get("url") != source["url"] or
                    any(old.get(k) != v for k, v in hashes.items())):
                raise ValueError(f"Different source receipt at {receipt}")
        else:
            info = dict(hashes, file=name, url=source["url"], recorded_utc=stats.timestamp(),
                        metadata_md5=release["metadata_md5"], verified_release=release["checked_on"],
                        reference_manifest_sha256=stats.io_gwas.checksum(HERE / "releases.json"),
                        harmonisation_report=release.get("harmonisation_report"))
            stats.io_gwas.atomic_json(receipt, info)
        print(f"Verified {name} ({hashes['bytes']} bytes), SHA-256 {hashes['sha256']}")
    return path


def cache(root):
    """Check cached data with the original receipt checks, without new transfers."""
    source = stats.registry()["crohn"]
    name = Path(urlsplit(source["url"]).path).name
    if not (root / "raw/gwas/crohn" / (name + ".json")).is_file() or not (
            root / "derived/gwas/crohn/READY").is_file():
        raise FileNotFoundError("Expected completed Crohn's disease inputs")
    stats.prepare(root, source)
    print("Verified the existing Crohn's disease statistics")
    for chrom in range(1, 23):
        marker = root / "derived/ld" / f"chr{chrom}.READY"
        if not marker.is_file():
            raise FileNotFoundError(marker)
        ld.prepare(root, chrom, None, offline=True)
    print("Verified all 22 existing LD chromosomes")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("task", choices=("ad", "platelet_count", "check-cache"))
    parser.add_argument("--download-only", action="store_true")
    args = parser.parse_args()
    root = args.root.resolve()
    if args.task == "check-cache":
        cache(root)
        return
    release = json.loads((HERE / "releases.json").read_text(encoding="utf-8"))[args.task]
    source = source_for(stats.registry()[args.task], release)
    stage(root, source, release)
    if not args.download_only:
        dest = stats.prepare(root, source)
        metadata = json.loads((dest / "metadata.json").read_text(encoding="utf-8"))
        if metadata["counts"]["source_rows"] != release["rows"]:
            raise ValueError("Parsed row count differs from the verified archive")
        print(f"Completed {dest} with {release['rows']} source rows")


if __name__ == "__main__":
    main()
