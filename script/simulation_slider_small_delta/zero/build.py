"""Package only the additional scripts. Keep the existing RCC fit engine intact."""
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED


def build():
    here = Path(__file__).resolve().parent
    root = here.parents[2]
    plots = root / "script/figure_manuscript"
    files = [here / name for name in ("run.R", "combine.R", "README.md")]
    files += [plots / name for name in ("15_small_delta.R", "16_small_delta_by_pve.R")]
    target = root / "delta_zero.zip"
    with ZipFile(target, "w", compression=ZIP_DEFLATED) as archive:
        for path in files:
            archive.write(path, "delta_zero/" + path.name)
    with ZipFile(target) as archive:
        assert archive.testzip() is None
        assert all(archive.read("delta_zero/" + path.name) == path.read_bytes() for path in files)
    print(target)


if __name__ == "__main__":
    build()
