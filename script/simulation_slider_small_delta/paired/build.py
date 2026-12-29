"""Build a self-contained script bundle. The two completed simulation plans stay on RCC."""
import csv
from pathlib import Path
from io import StringIO
from hashlib import sha256
from zipfile import ZipFile, ZIP_DEFLATED


def build(snp=False):
    here = Path(__file__).resolve().parent
    src = here.parent
    root = src.parents[1]
    figures = src.parent / "figure_manuscript"
    files = {name: (here / name).read_bytes() for name in (
        "paired.R", "run.R", "report.R", "purity.R", "scheduler.R", "README.md",
        "tests/test_archive.R", "tests/test_report.R"
    )}
    for name in ("design.R", "genotypes.R", "fit_models.R", "metrics.R",
                 "summaries.R", "uniform.R"):
        files[name] = (src / name).read_bytes()
    for name in ("15_small_delta.R", "16_small_delta_by_pve.R"):
        files[name] = (figures / name).read_bytes()
    files["genes_protein_coding.txt"] = (root / "data/genes_protein_coding.txt").read_bytes()
    with (src / "npmle.csv").open(newline="",encoding="utf-8") as f:
        reader = csv.DictReader(f)
        priors = [r for r in reader if r["tissue"] != "Kidney"]
    assert len(priors) == len({r["tissue"] for r in priors}) == 21
    buf = StringIO()
    w = csv.DictWriter(buf, fieldnames=reader.fieldnames, lineterminator="\n")
    w.writeheader()
    w.writerows(priors)
    files["npmle_21.csv"] = buf.getvalue().encode()
    name = "delta_mix_snp" if snp else "delta_paired"
    if snp:
        files["mix_snp.R"] = (src.parent / "generate_summary/susie_mix/mix_snp.R").read_bytes()
        files["mix_compare.R"] = (here / "mix_compare.R").read_bytes()
        files["tests/test_mix_compare.R"] = (here / "tests/test_mix_compare.R").read_bytes()
        files["README.md"] = ((here / "README_snp.md").read_bytes() + b"\n" +
                              files["README.md"].replace(b"delta_paired", b"delta_mix_snp")
                              .replace(b"paired_full", b"paired_snp_full")
                              .replace(b"paired_pilot", b"paired_snp_pilot"))
    files["SHA256SUMS.txt"] = "".join(
        f"{sha256(v).hexdigest()}  {k}\n" for k,v in sorted(files.items())
    ).encode()
    zipfile = root / (name + ".zip")
    with ZipFile(zipfile,"w",compression=ZIP_DEFLATED) as z:
        for k,v in sorted(files.items()):
            z.writestr(name + "/" + k, v)
    with ZipFile(zipfile) as z:
        assert z.testzip() is None
        assert all(z.read(name + "/" + k) == v for k,v in files.items())
    print(zipfile,zipfile.stat().st_size,sha256(zipfile.read_bytes()).hexdigest())


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--mix-snp", action="store_true")
    build(parser.parse_args().mix_snp)
