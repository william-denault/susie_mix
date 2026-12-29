"""Create the transfer archive from an explicit list of summary files."""
from pathlib import Path
import sys
import zipfile

def pack(folder):
    names = ["sets.csv","regions.csv","components.csv","pips.csv","inputs.csv",
             "provenance.txt","COMPLETE"]
    if not all((folder/n).is_file() and (folder/n).stat().st_size > 0 for n in names):
        raise ValueError("Missing summary. Check the worker log.")
    dest = folder / "review.zip"
    with zipfile.ZipFile(dest, "x", compression=zipfile.ZIP_DEFLATED) as f:
        for n in names:
            f.write(folder / n, folder.name + "/" + n)
    with zipfile.ZipFile(dest) as f:
        if len(f.namelist()) != len(names) or f.testzip() is not None:
            raise ValueError("Invalid review archive")
    print("Sync", dest)
    print("Original diagnostic and additive_fit.rds remain on RCC.")

if __name__ == "__main__":
    pack(Path(sys.argv[1]))
