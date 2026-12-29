"""Create the uniform-prior RCC archive from project sources, without donor data."""
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo


def build():
    here = Path(__file__).resolve().parent
    project = here.parents[1]
    figures = here.parent / "figure_manuscript"
    files = {name: (here / name).read_bytes() for name in (
        "design.R", "fit_models.R", "genotypes.R", "metrics.R", "plot.R",
        "run.R", "summaries.R", "uniform.R", "tests/test_design.R",
        "tests/test_fit_models.R", "tests/test_uniform.R", "vendor/susieR_0.14.2.tar.gz"
    )}
    for name in ("15_small_delta.R", "16_small_delta_by_pve.R"):
        files[name] = (figures / name).read_bytes()
    files["profile.txt"] = b"uniform\n"
    files["README.md"] = (here / "README_uniform.md").read_bytes()
    files["genes_protein_coding.txt"] = (project / "data/genes_protein_coding.txt").read_bytes()
    files["SHA256SUMS.txt"] = "".join(
        f"{sha256(data).hexdigest()}  {name}\n" for name, data in sorted(files.items())
    ).encode()
    buf = BytesIO()
    with ZipFile(buf, "w") as out:
        for name, data in sorted(files.items()):
            entry = ZipInfo("delta_uniform/" + name)
            entry.create_system = 3
            entry.external_attr = 0o100644 << 16
            out.writestr(entry, data, compress_type=ZIP_DEFLATED)
    with ZipFile(buf) as archive:
        assert archive.testzip() is None
        assert all(archive.read("delta_uniform/" + k) == v for k, v in files.items())
    payload = buf.getvalue()
    for folder in (project, project / "output"):
        folder.mkdir(exist_ok=True)
        path = folder / "delta_uniform.zip"
        path.write_bytes(payload)
        print(path, len(payload), sha256(payload).hexdigest())


if __name__ == "__main__":
    build()
