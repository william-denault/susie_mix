#!/usr/bin/env python3
"""Private, source-preserving tar snapshots for retired Slider EM rounds 000 to 024."""
import argparse
import csv
import datetime
import gzip
import hashlib
import json
import os
from pathlib import Path
import stat
import tarfile
import tempfile


OLD = "results_slide_prior_em"
OUTPUT = "archive/em/online_history"
BLOCK = 1024 * 1024


def check(ok, message):
    if not ok:
        raise ValueError(message)


def plain(path, is_dir):
    s = os.lstat(str(path))
    check(not (getattr(s, "st_file_attributes", 0) & 0x400) and
          (stat.S_ISDIR(s.st_mode) if is_dir else stat.S_ISREG(s.st_mode)),
          "Unexpected type or link at " + str(path))
    return s


def check_round(root, n):
    check(0 <= n <= 24, "Only rounds 000 through 024 are eligible")
    parent = root / OLD
    plain(parent, True)
    src = parent / ("iteration_%03d" % n)
    plain(src, True)
    ledger = parent / "iteration_summary.csv"
    plain(ledger, False)
    with ledger.open(encoding="utf-8-sig", newline="") as f:
        rows = [r for r in csv.DictReader(f) if int(r["iteration"]) == n]
    check(len(rows) == 1, "Missing or duplicate ledger row for " + src.name)
    row = rows[0]
    status = row["status"].strip().lower()
    historical = (n < 14 and status == "historical") or (n == 14 and status == "source_checkpoint")
    done = (status == "completed" and row["completed"].upper() in ("TRUE", "1", "T")
            and row["updates_planned"].isdigit() and int(row["updates_planned"]) > 0
            and row["updates_planned"] == row["updates_completed"])
    check(historical or done, "Round is live, incomplete or unknown: " + src.name)
    # All 25 result directories were empty in the reviewed RCC inventory.
    plain(src / "results", True)
    check(next((src / "results").iterdir(), None) is None, "Nonempty results in " + src.name)
    return src, row


def fingerprint(s):
    # On Windows fstat and lstat can give different ctime semantics for
    # the same file. Keep the additional inode change check on RCC.
    fields = (s.st_dev, s.st_ino, s.st_mode, s.st_size, s.st_mtime_ns)
    return fields if os.name == "nt" else fields + (s.st_ctime_ns,)


def entries(src):
    """Stream sorted entries. Hold at most one directory listing per depth."""
    def walk(path):
        s = os.lstat(str(path))
        directory = stat.S_ISDIR(s.st_mode)
        check((directory or stat.S_ISREG(s.st_mode)) and
              not (getattr(s, "st_file_attributes", 0) & 0x400),
              "Refusing link or special file " + str(path))
        if directory and path.name.lower() in {"results", "raw", "fits", "fit", "raw_results"}:
            check(next(path.iterdir(), None) is None, "Nonempty fit directory " + str(path))
        yield path, s
        if directory:
            for name in sorted(os.listdir(str(path))):
                yield from walk(path / name)
            check(fingerprint(s) == fingerprint(plain(path, True)), "Directory changed " + str(path))
    return walk(src)


def header(root, path, s):
    item = tarfile.TarInfo(path.relative_to(root).as_posix())
    item.mode = stat.S_IMODE(s.st_mode)
    item.uid, item.gid = s.st_uid, s.st_gid
    seconds, ns = divmod(s.st_mtime_ns, 10**9)
    item.mtime = seconds
    item.pax_headers["mtime"] = "%d.%09d" % (seconds, ns)
    if stat.S_ISDIR(s.st_mode):
        item.type = tarfile.DIRTYPE
    else:
        item.size = s.st_size
    return item


def check_source(f, s, path):
    check(fingerprint(os.fstat(f.fileno())) == fingerprint(s),
          "Source changed during read " + str(path))


def write_tree(root, src, target):
    with target.open("xb") as file, gzip.GzipFile(filename="", mode="wb", fileobj=file,
                                                   compresslevel=1, mtime=0) as gz:
        with tarfile.open(fileobj=gz, mode="w|", format=tarfile.PAX_FORMAT) as tar:
            for path, s in entries(src):
                item = header(root, path, s)
                if item.isdir():
                    tar.addfile(item)
                else:
                    with path.open("rb") as f:
                        check_source(f, s, path)
                        tar.addfile(item, f)
                        check_source(f, s, path)
                tar.members.clear()  # Python 3.6 caches even streamed headers
        gz.close()
        file.flush()
        os.fsync(file.fileno())


def verify_tree(root, src, target):
    """Independently walk the tree and compare every decompressed member without extracting."""
    counts = {"files": 0, "directories": 0, "bytes": 0}
    with gzip.open(str(target), "rb") as gz:
        with tarfile.open(fileobj=gz, mode="r|") as tar:
            for path, s in entries(src):
                expected = header(root, path, s)
                item = tar.next()
                check(item is not None and all(getattr(item, k) == getattr(expected, k)
                      for k in ("name","type","size","mode","uid","gid")) and
                      item.pax_headers["mtime"] == expected.pax_headers["mtime"],
                      "Archive metadata mismatch " + str(path))
                if item.isdir():
                    counts["directories"] += 1
                else:
                    with path.open("rb") as f, tar.extractfile(item) as stored:
                        check_source(f, s, path)
                        remaining = item.size
                        while remaining:
                            n = min(BLOCK, remaining)
                            data = f.read(n)
                            check(len(data) == n and data == stored.read(n),
                                  "Archive bytes differ " + str(path))
                            remaining -= n
                        check(not f.read(1) and not stored.read(1), "Size changed " + str(path))
                        check_source(f, s, path)
                    counts["files"] += 1
                    counts["bytes"] += item.size
                tar.members.clear()
            check(tar.next() is None, "Unexpected extra archive member")
        while gz.read(BLOCK):  # validate the gzip trailer and CRC
            pass
    return counts


def digest(target):
    h = hashlib.sha256()
    with target.open("rb") as f:
        for data in iter(lambda: f.read(BLOCK), b""):
            h.update(data)
    return h.hexdigest()


def verify_snapshot(path, src, row):
    plain(path, True)
    name = src.name + ".tar.gz"
    for entry in (name, name + ".sha256", "verified.json"):
        plain(path / entry, False)
    receipt = json.loads((path / "verified.json").read_text(encoding="utf-8"))
    sha = digest(path / name)
    check(receipt["source"] == OLD + "/" + src.name and receipt["ledger"] == row and
          receipt["byte_comparison"] is True and sha == receipt["sha256"] and
          (path / (name + ".sha256")).read_text() == sha + "  " + name + "\n",
          "Existing snapshot or ledger mismatch. Preserving " + str(path))
    return receipt


def archive_round(root, n):
    src, row = check_round(root, n)
    folder = root
    for name in OUTPUT.split("/"):
        folder = folder / name
        folder.mkdir(mode=0o700, exist_ok=True)
        plain(folder, True)
    dest = folder / src.name
    if os.path.lexists(str(dest)):
        previous = verify_snapshot(dest, src, row)
        print("Previously verified, checksum matches", dest, previous["files"], "files")
        return previous
    with tempfile.TemporaryDirectory(prefix="." + src.name + "_", dir=str(folder)) as tmp:
        staging = Path(tmp) / src.name
        staging.mkdir(mode=0o700)
        target = staging / (src.name + ".tar.gz")
        print("Writing", src.name)
        write_tree(root, src, target)
        sha = digest(target)
        print("Comparing all members against", src.name)
        result = verify_tree(root, src, target)
        check(check_round(root, n)[1] == row, "Ledger changed for " + src.name)
        result.update(source=OLD + "/" + src.name, ledger=row, byte_comparison=True,
                      sha256=sha, verified_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
        (staging / (target.name + ".sha256")).write_text(sha + "  " + target.name + "\n")
        (staging / "verified.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
        verify_snapshot(staging, src, row)
        check(not os.path.lexists(str(dest)), "Destination appeared " + str(dest))
        os.rename(str(staging), str(dest))  # only the newly created staging directory
    print("Published", dest, result["files"], "files", result["bytes"], "bytes")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scope", choices=("pilot", "full"))
    args = parser.parse_args()
    os.umask(0o077)
    for number in ([24] if args.scope == "pilot" else range(25)):
        archive_round(Path.cwd().resolve(), number)
