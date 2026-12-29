"""Apply the deployed parser and the audited AD and platelet download fixes."""
import argparse
import http.client
import json
import os
from pathlib import Path
import re
import sys
import time
from urllib.parse import urlsplit
from urllib.request import Request, urlopen

ENGINE = Path(__file__).resolve().parent / "engine"
if not ENGINE.is_dir():
    ENGINE = Path("script/analysis_slider_npmle_unimod").resolve()
sys.path.insert(0, str(ENGINE))
import prepare_gwas_stats as stats
from gwas_resume import recover

basic_fetch = stats.fetch


def block(url, start, end, size=None):
    for attempt in range(6):
        try:
            req = Request(url, headers={"Range": f"bytes={start}-{end}", "Accept-Encoding": "identity"})
            with urlopen(req, timeout=180) as r:
                if r.status == 200 and start == end == 0:
                    return None, None
                m = re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)", r.headers.get("Content-Range",""))
                if (r.status != 206 or not r.geturl().startswith("https://") or not m or
                        (int(m[1]), int(m[2])) != (start, end) or (size and int(m[3]) != size)):
                    raise OSError("Unexpected EBI range response")
                data = r.read(end - start + 2)
                if len(data) != end - start + 1:
                    raise OSError("Incomplete range")
                return data, int(m[3])
        except (OSError, http.client.HTTPException):
            if attempt == 5:
                raise
            time.sleep(2**attempt)


def ranged(source, target):
    url, md5 = source["url"], source.get("md5")
    if urlsplit(url).hostname != "ftp.ebi.ac.uk" or not md5:
        return basic_fetch(source, target)
    _, size = block(url, 0, 0)
    if size is None:
        return basic_fetch(source, target)
    part = target.parent.parent / ("." + target.name + "." + md5 + ".partial")
    step = 32*1024**2
    for trial in range(2):
        n = part.stat().st_size if part.exists() else 0
        with part.open("ab") as out:
            for start in range(n, size, step):
                chunk, _ = block(url, start, min(size,start+step)-1, size)
                out.write(chunk)
                out.flush()
                print(source["trait_id"],out.tell(),"/",size,flush=True)
        if part.stat().st_size == size and stats.io_gwas.checksum(part, "md5").lower() == md5.lower():
            part.rename(target)
            return dict(downloaded_utc=stats.timestamp(),final_url=url,transfer="verified EBI ranges")
        if trial or not n:
            raise ValueError("Archive differs from the frozen release: " + target.name)
        part.rename(part.with_name(part.name + ".invalid-" + str(time.time_ns())))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--trait", required=True)
    parser.add_argument("--download-only", action="store_true")
    args = parser.parse_args()
    root, t = args.root.resolve(), args.trait
    source = stats.registry()[t]
    if not stats.rss_eligible(source) or source.get("terms") or source.get("post"):
        raise ValueError("Not a public European ancestry trait in the registry")
    release = None
    if t in ("ad","platelet_count"):
        release = json.loads((ENGINE / "gwas_resume/releases.json").read_text())[t]
        source = recover.source_for(source, release)
    supplied = None
    if os.getenv("CORE47_DIR"):
        candidate = Path(os.environ["CORE47_DIR"]) / t / Path(urlsplit(source["url"]).path).name
        if candidate.is_file():
            supplied = candidate
    if release and supplied is None:
        recover.stage(root, source, release)
    stats.fetch = ranged
    dest = stats.prepare(root, source, supplied=supplied, download_only=args.download_only)
    if release and not args.download_only:
        meta = json.loads((dest / "metadata.json").read_text())
        if (meta["counts"]["source_rows"] != release["rows"] or
                meta["settings"]["original"]["sha256"] != release["sha256"]):
            raise ValueError("Release verification failed")
    print(dest)


if __name__ == "__main__":
    main()
