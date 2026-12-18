"""Check the actual GWAS and LD servers with the worker's Python and TLS settings."""
import hashlib
import http.client
import os
from pathlib import Path
import ssl
import sys
from urllib.error import HTTPError, URLError
from urllib.parse import urlsplit
from urllib.request import Request, urlopen

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import prepare_gwas_ld as ld
import prepare_gwas_stats as stats


def ca_files():
    # An empty value means the Python/OpenSSL default, with no SSL_CERT_FILE override.
    paths = [os.getenv("SSL_CERT_FILE", ""), "", "/etc/pki/tls/certs/ca-bundle.crt",
             "/etc/pki/ca-trust/extracted/pem/tls-ca-bundle.pem",
             "/etc/ssl/certs/ca-certificates.crt", "/etc/ssl/cert.pem"]
    try:
        import certifi
        paths.append(certifi.where())
    except ImportError:
        pass
    seen = set()
    for path in paths:
        if path and not os.path.isfile(path):
            continue
        key = os.path.realpath(path) if path else ""
        if key not in seen:
            seen.add(key)
            yield os.path.abspath(path) if path else ""


def needs(root):
    releases = stats.registry()
    for trait in os.getenv("GWAS_TRAITS", "ad,crohn,platelet_count").split(","):
        url = releases[trait]["url"]
        name = Path(urlsplit(url).path).name
        folder = root / "raw/gwas" / trait
        if not (folder / (name + ".json")).is_file():
            yield trait, url, b"\x1f\x8b" if name.endswith(".gz") else b"", None
    if os.getenv("GWAS_LD_BFILE"):
        return
    # Test both metadata URLs and one missing archive. Full verifications stay
    # in the unchanged array workers, including when every file is cached.
    cached = root / "raw/ld"
    for name, (url, size, digest) in ld.METADATA.items():
        if not (cached / name).is_file():
            yield name, url, b"", (size, digest)
    chroms = os.getenv("GWAS_CHROMS") or ",".join(map(str, range(1, 23)))
    for chrom in reversed(chroms.split(",")):
        for name, (url, _, _) in ld.sources(int(chrom)).items():
            if name.endswith(".zst") and not (cached / name).is_file():
                yield name, url, b"\x28\xb5\x2f\xfd", None
                return


def probe(url, magic, pinned):
    if urlsplit(url).scheme != "https":
        raise ValueError("Expected an HTTPS URL")
    request = Request(url, headers={"User-Agent": "SuSiE-Slider-followup/1.0"}) if magic == b"\x1f\x8b" else url
    # Do a normal GET to follow the same redirects as the downloaders. No archive is saved.
    with urlopen(request, timeout=60) as response:
        if response.status != 200 or urlsplit(response.geturl()).scheme != "https":
            raise ValueError("Expected a final HTTPS 200 response")
        data = response.read(pinned[0] + 1 if pinned else 4)
        if pinned:
            if (len(data), hashlib.sha256(data).hexdigest()) != pinned:
                raise ValueError("Metadata differs from the pinned release")
        elif not data or not data.startswith(magic) or response.headers.get_content_type() == "text/html":
            raise ValueError("Unexpected file header or HTML response")


def choose(targets):
    if not targets:
        print("All starter sources are staged. Workers will verify the cached files.", file=sys.stderr)
        return os.getenv("SSL_CERT_FILE", "")
    tried = []
    for path in ca_files():
        if path:
            os.environ["SSL_CERT_FILE"] = path
        else:
            os.environ.pop("SSL_CERT_FILE", None)
        where = path or "Python default"
        print(f"Testing trust store {where}", file=sys.stderr)
        for label, url, magic, pinned in targets:
            host = urlsplit(url).hostname
            try:
                probe(url, magic, pinned)
            except (OSError, http.client.HTTPException, ValueError) as exc:
                cause = exc.reason if isinstance(exc, URLError) else exc
                if isinstance(cause, ssl.SSLCertVerificationError):
                    print(f"{host} ({label}) certificate verification failed. {cause}", file=sys.stderr)
                    tried.append(where)
                    break
                reason = f"HTTP {exc.code}" if isinstance(exc, HTTPError) else str(cause)
                raise RuntimeError(f"{host} ({label}) failed. {reason}") from None
            print(f"PASS {host} ({label})", file=sys.stderr)
        else:
            return path
    raise RuntimeError(f"Certificate verification failed with all {len(tried)} available settings.")


if __name__ == "__main__":
    try:
        selected = choose(list(needs(Path(sys.argv[1]))))
    except (KeyError, ValueError, RuntimeError, OSError) as error:
        sys.exit(f"{error}\nCheck network access or stage the original files on a transfer node.")
    # stdout is read by the Bash launcher. An empty line selects the Python default.
    print(selected)
