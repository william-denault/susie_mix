"""Stage UCSC chains with the deployed GWAS engine's locked receipt writer."""
from pathlib import Path
import hashlib
import json
import os
import sys

HERE = Path(__file__).resolve().parent
ENGINE = HERE.parent / "gwas_coloc/engine"
CHAINS = {
    "hg19": ("b98bdc3f4942e6b0f8b55fd830edc206",
             "3830230bea2d5850e61b088edb25ec667eeb08df555a53ec3ac25c2a3542302d"),
    "hg18": ("cb4ba08996a10b0ded40fae00987d1c8",
             "5dce497acbdaee42ba03e00726bec895e69c5f22a15b7f2522e87d04d852f9aa"),
}


def verify(path, sha):
    if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != sha:
        raise ValueError(f"Missing or conflicting bytes at {path}. Preserve this file and inspect it.")


def offline(*args, **kwargs):
    raise RuntimeError("Unexpected download request. No network transfer allowed during chain repair.")


def install(root):
    if not (ENGINE / "prepare_gwas_stats.py").is_file():
        raise ValueError("Extract the GWAS bundle in this project before installing the maps.")
    sys.path.insert(0, str(ENGINE))
    import prepare_gwas_stats as stats
    stats.fetch = offline
    folder = root / "raw/chains"
    staged = []
    for build, (md5, sha) in CHAINS.items():
        name = build + "ToHg38.over.chain.gz"
        url = f"https://hgdownload.soe.ucsc.edu/goldenPath/{build}/liftOver/{name}"
        payload = HERE / "source" / name
        verify(payload, sha)
        target = folder / name
        receipt = folder / (name + ".json")
        if target.exists() or target.is_symlink() or receipt.exists():
            verify(target, sha)
        if receipt.exists():
            old = json.loads(receipt.read_text(encoding="utf8"))
            if old["file"] != name or old["url"] != url:
                raise ValueError(f"Conflicting receipt. Preserve {receipt} for inspection.")
            stats.verify_source(dict(url=url, md5=md5), target, old)
        staged.append((payload, dict(url=url, md5=md5), sha))
    for payload, source, sha in staged:
        path, record = stats.original(source, folder, supplied=payload)
        # Reopen through the same no-supplied-file path used by core47 and Pan-UKB.
        cached, check = stats.original(dict(url=source["url"]), folder)
        if path != cached or check != record or check["sha256"] != sha:
            raise ValueError(f"Cache verification failed for {path}")
        print("PASS", path.name, "and receipt", flush=True)
    print("Both chains are ready in", folder)
    print("No Slurm jobs were submitted. Resume incomplete traits after the active run drains.")


if __name__ == "__main__":
    if len(sys.argv) != 1:
        sys.exit("Use bash job/enrichment/slider_gwas_chains.sh")
    try:
        install(Path(os.environ.get("FU_INPUT", "data/slider_enrichment_coloc")).resolve())
    except (KeyError, ValueError, OSError, RuntimeError) as error:
        sys.exit(str(error))
