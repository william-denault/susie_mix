#!/usr/bin/env python3
"""Prepare one chromosome of the unrelated EUR 1000 Genomes GRCh38 LD panel."""
import argparse
import contextlib
import csv
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile
import time
from urllib.request import urlopen


# PLINK resources, phase3_b38b: 20220422_3202_phased_SNV_INDEL_SV, no rsID
# substitution. These chromosome links and lengths were checked 2026-12-17.
# https://www.cog-genomics.org/plink/2.0/resources
RELEASE = "1000G_NYGC_20220422_3202_GRCh38"
PSAM = "hg38_corrected.psam"
KING = "deg2_hg38.king.cutoff.out.id"
METADATA = {
    PSAM: ("https://www.dropbox.com/scl/fi/u5udzzaibgyvxzfnjcvjc/hg38_corrected.psam"
           "?rlkey=oecjnk4vmbhc8b1p202l0ih4x&dl=1", 77820,
           "727a01b637d5e1ef02516a53069dc552b1fa46f442004ad50ea3d069c7741cdd"),
    KING: ("https://www.dropbox.com/s/4zhmxpk5oclfplp/deg2_hg38.king.cutoff.out.id?dl=1", 5037,
           "22094d03c593276ba88ea5c564e106bab2a755f0d2a3e6c77aaff2f8bcd83b66")
}
IID_DIGEST = "efeba712e63cbd5a4469dd0b2fda1a2ea552c3cf7b3ecc54bdbf0269ff3b2766"
# PGEN download ID and bytes, PVAR download ID and bytes.
ARCHIVES = {
    1: ("k5tul2pe5wytjlz", 247904680, "vup5ejzkbjbsyed", 28556832),
    2: ("nsgqqahbfk4u9r8", 259385988, "yac4wj78p9bar9c", 30509425),
    3: ("q400ppmtps05147", 214461942, "nt343zsmvhixwxk", 25236991),
    4: ("63acikvz57nnc1z", 205498493, "biavyl3kqnh1l7b", 24825136),
    5: ("wg01ye3cn06mm8e", 192426965, "dz5oalwg026xvzc", 22600481),
    6: ("7l4ozeaze53mlny", 186565413, "k0bt1fbps94xq1m", 21705548),
    7: ("qiqiq91gjnlejj5", 184962749, "pyujurf6jm19xet", 21142575),
    8: ("dvtewdfrsa63orj", 166805375, "okdtq4aivycsda3", 19320230),
    9: ("321ercemdimyh8j", 147037867, "68nx1l6rm6ygbm1", 15894331),
    10: ("767hbzu2qycx46q", 157783791, "ybc5s9wiszsm989", 18018546),
    11: ("jiykipnk2qleubn", 147419769, "bgo6ybukvjjjjtx", 17341732),
    12: ("gqbwlavrm2rfm3m", 149780194, "k2nas2p7cgqcn1k", 17279692),
    13: ("f5xfqfc8g5lh70s", 111768367, "3aa7tkd86vqjrye", 12698977),
    14: ("lzfa4xnuacwwpus", 103298712, "luh7ctoyhwvq905", 12054979),
    15: ("b3zp9p0bb21hrht", 101758813, "ykeeo0vob5g87ql", 10721172),
    16: ("bwyzc8qo7jtk8uj", 112037090, "inxxjr2q48xrcfv", 12266059),
    17: ("wnjclot6ksza8ru", 99476785, "1n2p43u46vu5gj2", 10639271),
    18: ("8g92e4f61yqyvas", 91801865, "va9u1s8pbbes3d2", 10325171),
    19: ("xfyp8uymflqts78", 84475000, "nr4rkcsebql3u0p", 8300612),
    20: ("mt3aysjwa4j1wq9", 77561033, "1sykdo561s800t4", 8277305),
    21: ("vg3nm4k6fzu452q", 48722330, "1dubtkg4ltjnrd8", 5212527),
    22: ("5lo7f0htegcrwan", 52932173, "kn6st9s2egczt46", 5256172)
}


def sources(chrom):
    pg, ng, pv, nv = ARCHIVES[chrom]
    result = METADATA.copy()
    for suffix, token, n in ((".pgen.zst", pg, ng), ("_noannot.pvar.zst", pv, nv)):
        name = f"chr{chrom}_hg38{suffix}"
        result[name] = (f"https://www.dropbox.com/s/{token}/{name}?dl=1", n, None)
    return result


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


@contextlib.contextmanager
def lock(path):
    with path.open("a+b") as handle:
        if os.name == "nt":
            import msvcrt
            handle.seek(0)
            msvcrt.locking(handle.fileno(), msvcrt.LK_LOCK, 1)
        else:
            import fcntl
            fcntl.flock(handle, fcntl.LOCK_EX)
        yield  # The lock is released when its handle closes.


def publish(path, data):
    if isinstance(data, dict):
        data = (json.dumps(data, indent=2) + "\n").encode()
    if path.exists():
        if path.read_bytes() != data:
            raise ValueError(f"Different content exists in {path}. Choose a fresh data directory.")
        return
    with tempfile.TemporaryDirectory(dir=path.parent) as stage:
        temp = Path(stage) / path.name
        temp.write_bytes(data)
        temp.replace(path)


def check(path, size, digest):
    if path.stat().st_size != size:
        raise ValueError(f"Unexpected byte count for {path.name}")
    if path.name.endswith(".zst"):
        with path.open("rb") as stream:
            if stream.read(4) != b"\x28\xb5\x2f\xfd":
                raise ValueError(f"Expected a Zstandard archive: {path.name}")
    actual = sha(path)
    if digest and actual != digest:
        raise ValueError(f"SHA256 mismatch for {path.name}")
    return actual


def fetch(path, spec, offline):
    url, size, pinned = spec
    receipt = path.with_name(path.name + ".json")
    if receipt.exists():
        prev = json.loads(receipt.read_text(encoding="utf8"))
        if (prev.get("url") != url or prev.get("release") != RELEASE or not path.is_file()
                or prev.get("bytes") != size or not prev.get("sha256")
                or (pinned and prev["sha256"] != pinned)):
            raise ValueError(f"Inconsistent cached LD file or release: {path}")
        return check(path, size, prev["sha256"])
    origin = "pre-staged"
    if not path.exists():
        if offline:
            raise FileNotFoundError(f"Missing staged LD file {path}")
        origin = "download"
        with tempfile.TemporaryDirectory(dir=path.parent) as stage:
            temp = Path(stage) / path.name
            for attempt in range(3):
                try:
                    with urlopen(url, timeout=180) as response, temp.open("wb") as out:
                        if response.status != 200 or not response.geturl().startswith("https://"):
                            raise ValueError(f"Unexpected response for {path.name}")
                        for chunk in iter(lambda: response.read(1024 * 1024), b""):
                            out.write(chunk)
                    digest = check(temp, size, pinned)
                    temp.replace(path)
                    break
                except (OSError, ValueError):
                    if attempt == 2:
                        raise
                    time.sleep(2 ** attempt)
    else:
        digest = check(path, size, pinned)
    publish(receipt, dict(url=url, release=RELEASE, bytes=size, sha256=digest, origin=origin,
                          recorded_utc=datetime.now(timezone.utc).isoformat()))
    return digest


def eur_samples(raw):
    with (raw / PSAM).open(encoding="ascii") as f:
        samples = list(csv.DictReader(f, delimiter="\t"))
    excluded = (raw / KING).read_text(encoding="ascii").splitlines()
    ids = {row["#IID"] for row in samples}
    if (len(samples) != 3202 or len(ids) != 3202 or excluded[:1] != ["#IID"] or
            len(set(excluded[1:])) != 629 or not set(excluded[1:]).issubset(ids)):
        raise ValueError("Unexpected GRCh38 sample or KING metadata")
    keep = {row["#IID"] for row in samples if row["SuperPop"] == "EUR"} - set(excluded[1:])
    iids = ("\n".join(sorted(keep)) + "\n").encode()
    if (len(keep) != 525 or hashlib.sha256(iids).hexdigest() != IID_DIGEST or
            any(row["PAT"] in keep or row["MAT"] in keep for row in samples if row["#IID"] in keep)):
        raise ValueError("Unexpected European donor list or close pedigree relationship")
    return keep, b"#IID\n" + iids


def validate(prefix, chrom, donors):
    with prefix.with_suffix(".fam").open() as f:
        ids = [line.split()[1] for line in f]
    if set(ids) != donors or len(ids) != len(donors):
        raise ValueError("PLINK sample set differs from the selected European donors")
    label = str(chrom)
    last, seen, count = 0, set(), 0
    with prefix.with_suffix(".bim").open() as f:
        for count, line in enumerate(f, 1):
            fields = line.split()
            if len(fields) not in (5, 6):  # The centimorgan column is optional.
                raise ValueError(f"Invalid BIM column count in record {count}")
            c, name = fields[:2]
            pos, a1, a2 = fields[-3:]
            bp = int(pos)
            alleles = frozenset((a1, a2))
            if (c not in (label, "chr" + label) or bp < 1 or bp < last or len(alleles) != 2 or
                    not alleles.issubset("ACGT") or
                    name.removeprefix("chr") not in
                    (f"{label}:{pos}:{a1}:{a2}", f"{label}:{pos}:{a2}:{a1}")):
                raise ValueError(f"Invalid BIM record {count}: {name}")
            if bp != last:
                seen.clear()
            if alleles in seen:
                raise ValueError(f"Duplicate allele key {name}")
            seen.add(alleles)
            last = bp
    bed = prefix.with_suffix(".bed")
    with bed.open("rb") as f:
        if (not count or f.read(3) != b"\x6c\x1b\x01" or
                bed.stat().st_size != 3 + count * ((len(ids) + 3) // 4)):
            raise ValueError("Invalid or truncated PLINK BED")
    return count


def prepare(root, chrom, plink, offline=False, download_only=False):
    root = Path(root).resolve()
    raw, target = root / "raw/ld", root / "derived/ld"
    raw.mkdir(parents=True, exist_ok=True)
    target.mkdir(parents=True, exist_ok=True)
    spec = sources(chrom)
    with lock(target / "metadata.lock"):
        inputs = {name: fetch(raw / name, spec[name], offline) for name in METADATA}
        donors, keep = eur_samples(raw)
        publish(target / "EUR.keep", keep)

    prefix = target / f"chr{chrom}"
    with lock(prefix.with_suffix(".lock")):
        for name in spec.keys() - METADATA.keys():
            inputs[name] = fetch(raw / name, spec[name], offline)
        if download_only:
            return
        marker = prefix.with_suffix(".READY")
        identity = dict(schema=1, release=RELEASE, chromosome=chrom, build="GRCh38",
                        ancestry="EUR", samples=len(donors), iids_sha256=IID_DIGEST,
                        king_cutoff=0.0884, inputs=inputs)
        outputs = [prefix.with_suffix(ext) for ext in (".bed", ".bim", ".fam")]
        if marker.exists():
            old = json.loads(marker.read_text(encoding="utf8"))
            if (old["identity"] != identity or
                    old["outputs"] != {p.name: sha(p) for p in outputs}):
                raise ValueError(f"Cached LD panel changed: {marker}")
            return
        with tempfile.TemporaryDirectory(dir=target) as stage:
            tmp = Path(stage) / prefix.name
            pgen = tmp.with_suffix(".pgen")
            subprocess.run([plink, "--zst-decompress", raw / f"chr{chrom}_hg38.pgen.zst", pgen],
                           check=True)
            # PLINK reads the compressed PVAR directly. Longer alleles are given
            # missing IDs during loading and then excluded by the SNV filter.
            cmd = [plink, "--pgen", pgen, "--pvar", raw / f"chr{chrom}_hg38_noannot.pvar.zst",
                   "--psam", raw / PSAM, "--no-psam-pheno", "--keep", target / "EUR.keep",
                   "--chr", str(chrom),
                   "--min-alleles", "2", "--max-alleles", "2", "--snps-only", "just-acgt",
                   "--set-all-var-ids", "@:#:$r:$a", "--new-id-max-allele-len", "1", "missing",
                   "--rm-dup", "exclude-all", "--mac", "1", "--nonfounders",
                   "--threads", "1", "--memory", "4096", "--make-bed", "--out", tmp]
            subprocess.run(cmd, check=True)
            n = validate(tmp, chrom, donors)
            for path in outputs:
                staged = tmp.with_suffix(path.suffix)
                if path.exists() and sha(staged) != sha(path):
                    raise ValueError(f"Different LD output already exists: {path}")
                if not path.exists():
                    staged.replace(path)
            tmp.with_suffix(".log").replace(prefix.with_suffix(".log"))
            publish(marker, dict(identity=identity, variants=n, command=list(map(str, cmd)),
                                 outputs={p.name: sha(p) for p in outputs},
                                 created_utc=datetime.now(timezone.utc).isoformat()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--chrom", required=True, type=int, choices=range(1, 23))
    parser.add_argument("--plink", default="plink2")
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--download-only", action="store_true")
    args = parser.parse_args()
    prepare(args.root, args.chrom, args.plink, args.offline, args.download_only)
    print("Verified", "raw archives" if args.download_only else "GRCh38 EUR reference",
          f"chr{args.chrom}")
