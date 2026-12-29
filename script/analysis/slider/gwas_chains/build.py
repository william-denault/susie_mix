"""Build a standalone offline chain importer without replacing the deployed release."""
from pathlib import Path
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED
from hashlib import sha256
import sys
from install import CHAINS, verify


def build(out):
    app = Path("script/analysis/slider/gwas_chains")
    launch = Path("job/enrichment/slider_gwas_chains.sh")
    raw = Path("data/slider_enrichment_coloc/raw/chains")
    sources = [launch] + [app / p for p in ("install.py", "test_install.py", "README.md")]
    payload = {p:p for p in sources}
    for build_id, (_, digest) in CHAINS.items():
        name = build_id + "ToHg38.over.chain.gz"
        verify(raw / name, digest)
        payload[app / "source" / name] = raw / name
    files = {}
    for target, path in payload.items():
        if any(q.is_symlink() or getattr(q, "is_junction", lambda:False)() for q in (path, *path.parents)):
            raise ValueError(f"Expected a physical source at {path}")
        data = path.read_bytes()
        files[target] = data if path.suffix == ".gz" else data.replace(b"\r\n", b"\n")
    files[app / "SHA256SUMS.txt"] = "".join(
        f"{sha256(files[k]).hexdigest()}  {k.as_posix()}\n" for k in sorted(files)).encode()
    with ZipFile(out, "x") as archive:
        for path in sorted(files):
            info = ZipInfo(path.as_posix())
            info.create_system = 3
            info.external_attr = (0o100755 if path == launch else 0o100644) << 16
            archive.writestr(info, files[path], compress_type=ZIP_DEFLATED)
    with ZipFile(out) as archive:
        for path, expected in files.items():
            if archive.read(path.as_posix()) != expected:
                raise ValueError(path)
    print(out, out.stat().st_size, sha256(out.read_bytes()).hexdigest())


if __name__ == "__main__":
    build(Path(sys.argv[1]))
