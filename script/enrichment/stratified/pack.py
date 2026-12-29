"""Publish complete follow-up tables only. Compatible with RCC Python 3.6."""
from pathlib import Path
import hashlib
import os
import sys
import tempfile
import zipfile


REQUIRED = """
audit/inputs.csv audit/coloc_eligibility.csv audit/gwas_coverage.csv
audit/pilot.csv audit/provenance.txt audit/SHA256SUMS audit/README.md
cs/cs_estimates.csv cs/cs_contrasts.csv cs/cs_by_tissue.csv cs/cs_membership.csv
cs/slider_minus_mix.csv cs/slider_mix_pairs.csv cs/mpra_by_cs.csv
recurrence/member_counts.csv recurrence/member_qc.csv recurrence/member_enrichment.csv
recurrence/member_candidates.csv recurrence/member_mpra.csv recurrence/member_README.txt
recurrence/cs_lead_stats.csv recurrence/cs_lead_mpra.csv recurrence/cs_lead_candidates.csv
coloc/regions.csv coloc/coloc_pairs.csv coloc/no_segdup_coloc_pairs.csv coloc/bf_audit.csv
""".split()


def publish(root):
    tables = root / "tables"
    missing = [name for name in REQUIRED if not (tables / name).is_file()
               or not (tables / name).stat().st_size]
    if missing:
        raise RuntimeError("Incomplete study, missing " + ", ".join(missing))
    target = root / "review.zip"
    if target.exists():
        raise FileExistsError(str(target))
    files = sorted(p for p in tables.glob("*/*") if p.is_file() and
                   (p.suffix in (".csv", ".txt", ".md") or p.name == "SHA256SUMS"))
    with tempfile.NamedTemporaryFile(dir=str(root), delete=False) as handle:
        tmp = Path(handle.name)
    try:
        with zipfile.ZipFile(str(tmp), "w", compression=zipfile.ZIP_DEFLATED) as z:
            hashes = []
            for path in files:
                if path.is_symlink() or path.parent.is_symlink():
                    raise RuntimeError("Unexpected link " + str(path))
                name = path.relative_to(root).as_posix()
                z.write(str(path), name)
                h = hashlib.sha256()
                with path.open("rb") as f:
                    for block in iter(lambda: f.read(1024 * 1024), b""):
                        h.update(block)
                hashes.append(h.hexdigest() + "  " + name + "\n")
            z.writestr("TABLE_SHA256SUMS", "".join(hashes))
        with zipfile.ZipFile(str(tmp)) as z:
            if z.testzip() is not None:
                raise RuntimeError("ZIP verification failed")
        if os.name == "nt":
            # Windows rename is exclusive. Hard links may be unavailable.
            os.rename(str(tmp), str(target))
        else:
            os.link(str(tmp), str(target))
    finally:
        if tmp.exists():
            tmp.unlink()
    print("Transfer", target)


if __name__ == "__main__":
    publish(Path(sys.argv[1]))
