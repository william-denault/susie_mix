"""Package only the read-only review tables and provenance."""
import sys
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED

def pack(out):
    src = Path("tissue_dnase")
    files = ["tissue_dnase.pdf","primary.csv", "summary.csv", "by_tissue.csv", "coverage.csv",
             "interaction.csv", "support.csv", "leave_one_out.csv", "pairs.csv",
             "COMPLETE", "provenance.txt", "basis.txt", "SHA256SUMS"]
    items = [(out / f, f) for f in files] + [
        (src / f, f) for f in ("README.md", "tracks/manifest.csv", "tracks/sources.csv")]
    path = out / "review.zip"
    tmp = out / "review.tmp"
    if path.exists() or any(p.is_symlink() or not p.is_file() or p.stat().st_size < 1
                            for p, _ in items):
        raise RuntimeError("Review already exists or missing required result")
    with ZipFile(str(tmp), "w", ZIP_DEFLATED) as z:
        for p, name in items:
            z.write(str(p), name)
    with ZipFile(str(tmp)) as z:
        if z.testzip() or z.namelist() != [name for _, name in items]:
            raise RuntimeError("Review archive failed verification")
    tmp.rename(path)
    print("Sync", path)

if __name__ == "__main__":
    pack(Path(sys.argv[1]))
