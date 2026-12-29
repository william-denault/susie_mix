"""Checksum-pinned, resumable public object downloads. No credentials or signed URLs."""
import base64
import http.client
from pathlib import Path
import re
import shutil
import time
from urllib.error import HTTPError
from urllib.request import Request, urlopen

BLOCK = 32 * 1024 * 1024


def request(url, method, headers):
    if not re.fullmatch(r"https://(?:pan-ukb-us-east-1\.s3\.amazonaws\.com/sumstats_flat_files/"
                        r"[a-zA-Z0-9._-]+\.tsv\.bgz|storage\.googleapis\.com/finngen-public-data-r13/"
                        r"summary_stats/finngen_R13_[a-zA-Z0-9_]+\.gz)", url):
        raise ValueError("Use a supported public endpoint or a locally staged original")
    req = Request(url, method=method, headers={"Accept-Encoding": "identity", **headers})
    return urlopen(req, timeout=180)


def retry(operation):
    for attempt in range(5):
        try:
            return operation()
        except (OSError, http.client.HTTPException) as error:
            if (attempt == 4 or (isinstance(error, HTTPError) and error.code not in
                                 (408, 429, 500, 502, 503, 504))):
                raise
            time.sleep(2 ** attempt)


def google_release(source):
    # The public endpoint list contains case counts, but no object digests.
    with request(source["url"], "HEAD", {}) as r:
        if r.status != 200 or r.geturl() != source["url"]:
            raise ValueError("Unexpected object metadata response")
        hashes = ",".join(r.headers.get_all("x-goog-hash", []))
        match = re.search(r"(?:^|,)\s*md5=([a-zA-Z0-9+/=]+)", hashes)
        if not match:
            raise ValueError("Missing Google object digest. Supply the authorized local file instead.")
        md5 = base64.b64decode(match[1], validate=True).hex()
        total = int(r.headers.get("Content-Length", "0"))
        if len(md5) != 32 or total <= 0:
            raise ValueError("Invalid Google object metadata")
        return total, md5


def get_block(url, start, end, size):
    with request(url, "GET", {"Range": f"bytes={start}-{end}"}) as r:
        if (r.status != 206 or r.geturl() != url or
                r.headers.get("Content-Range") != f"bytes {start}-{end}/{size}"):
            raise OSError("Unverified HTTP byte range")
        b = r.read(end - start + 2)
        if len(b) != end - start + 1:
            raise OSError("Incomplete HTTP byte range")
        return b


def stage_bytes(source, dest, supplied, digests):
    """Publish a verified original or leave an unpublished, resumable partial."""
    if dest.exists():
        raise FileExistsError("Preserving an existing original")
    total, md5 = source.get("bytes"), source.get("md5")
    if supplied is not None:
        supplied = Path(supplied)
        info = digests(supplied)
        total = total or info["bytes"]
        md5 = md5 or info["md5"]
        if info["bytes"] != total or info["md5"] != md5 or not total:
            raise ValueError("Staged file disagrees with the release")
    elif source["panel"] == "finngen":
        total, remote_md5 = retry(lambda: google_release(source))
        if md5 and remote_md5 != md5:
            raise ValueError("Google object digest differs from the local FinnGen manifest")
        md5 = remote_md5
    if not total or not md5 or not re.fullmatch("[0-9a-f]{32}", md5):
        raise ValueError("Missing size or release digest")
    part = dest.with_name("." + dest.name + "." + md5 + ".part")
    if supplied is not None:
        shutil.copyfile(supplied, part)
    # Each completed range is retained on interruption. One full retry repairs
    # a bad previous partial. Never overwrite a previously published file.
    for attempt in range(2):
        if supplied is None:
            n = part.stat().st_size if part.exists() else 0
            if n > total:
                raise ValueError("Oversized partial GWAS object")
            with part.open("ab") as stream:
                for start in range(n, total, BLOCK):
                    stop = min(total, start + BLOCK) - 1
                    data = retry(lambda: get_block(source["url"], start, stop, total))
                    stream.write(data)
                    stream.flush()
                    if (stop + 1) == total or (start - n) % (8*BLOCK) == 0:
                        print(f"{source['trait_id']} {stop + 1}/{total} bytes", flush=True)
        info = digests(part)
        if info["bytes"] == total and info["md5"] == md5:
            if dest.exists():
                raise FileExistsError("Original appeared during transfer")
            part.rename(dest)
            return info
        if supplied is not None or attempt == 1:
            raise ValueError("GWAS file failed checksum verification")
        with part.open("wb"):
            pass
