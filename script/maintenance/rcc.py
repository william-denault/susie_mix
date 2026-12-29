#!/usr/bin/env python3
"""One read-only project audit. Only creates a new inventory report and review ZIP."""
import argparse
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile
import inventory
import organize


def audit(root):
    root = root.resolve(strict=True)
    report, errors = inventory.run(root, root / "inventory/rcc")
    rel = (report / "layout").relative_to(root).as_posix()
    # Build the review without a second project-wide dependency walk.
    # The full dependency check is reserved for explicit physical moves.
    organize.execute(root, out=rel)
    # Leave the potentially very large gene file table on the cluster.
    target = report / "review.zip"
    with ZipFile(str(target), "x", ZIP_DEFLATED) as z:
        for name in ("README.md","scripts.csv","directories.csv","references.csv","em_history.csv",
                     "links.csv","markers.csv","errors.csv","layout/layout.csv","layout/baseline.csv"):
            z.write(str(report / name), name)
    print("For review inside the project:", target)
    print("No moves, no job submissions. The full files.csv stays in", report)
    return 2 if errors else 0

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,default=Path("."))
    raise SystemExit(audit(parser.parse_args().root))
