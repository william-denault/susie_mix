"""Build an RCC bundle with optional public UCSC tracks. GWAS and eQTL data stay external."""
import argparse
import csv
import hashlib
from pathlib import Path
import shutil
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED, ZIP_STORED

import prepare_followup_tracks as tracks

code = Path(__file__).resolve().parent
root = code.parents[1]
out = root / "output"
runtime = root / "slider_fit_npmle_unimod/runtime"
files = [code / name for name in (
    "followup.R", "followup_inputs.R", "followup_fits.R", "followup_coloc.R",
    "followup_enrichment.R", "followup_inventory.R", "followup_leads.R", "followup_lead_plot.R",
    "followup_pip.R", "prepare_followup_tracks.py", "index_followup_gwas.py", "build_followup_bundle.py",
    "gwas_pipeline.R", "prepare_gwas_stats.py", "prepare_gwas_ld.py", "finemap_gwas.R",
    "prepare_mpra.py", "tests/test_prepare_mpra.py", "mpra_leads.R",
    "FOLLOWUP_GUIDE.md", "FOLLOWUP_FITS.md", "FOLLOWUP_ENRICHMENT.md", "FOLLOWUP_COLOC.md",
    "GWAS_GUIDE.md", "GWAS_STATS.md", "GWAS_LD.md", "GWAS_FINEMAP.md",
    "tests/test_followup_pipeline.R", "tests/test_followup_fits.R", "tests/test_followup_coloc.R",
    "tests/test_followup_enrichment.R", "tests/test_index_followup_gwas.py",
    "tests/test_followup_pip.R", "tests/test_gwas_pipeline.R", "tests/test_gwas_job.sh",
    "tests/test_prepare_gwas_stats.py", "tests/test_prepare_gwas_ld.py", "tests/test_finemap_gwas.R",
    "tests/test_prepare_followup_tracks.py", "tests/test_followup_job.sh")]
files.extend(root / "job" / name for name in ("slider_followup.sh", "slider_gwas.sh"))
dependencies = [runtime / name for name in ("slider_em_utils.R", "agreement_functions.R")]
support = code / "gwas_support"
registry = support if support.is_dir() else root / "script/analysis"
helpers = [registry / name for name in ("download_coloc_gwas.py", "coloc_gwas_sources.json",
                                         "coloc_biomarker_sources.json")]


def stream_sha(source):
    digest = hashlib.sha256()
    for block in iter(lambda: source.read(1024 * 1024), b""):
        digest.update(block)
    return digest.hexdigest()


def sha(data):
    if isinstance(data, Path):
        with data.open("rb") as f:
            return stream_sha(f)
    return hashlib.sha256(data).hexdigest()


def relative(path):
    return path.relative_to(root).as_posix()


def archive(target, contents):
    # Stream the original compressed downloads and large BEDs in both directions.
    with ZipFile(target, "w") as z:
        for name, payload in contents.items():
            entry = ZipInfo(name, date_time=(2026, 12, 17, 0, 0, 0))
            entry.create_system = 3
            entry.external_attr = (0o100755 if name.endswith(".sh") else 0o100644) << 16
            entry.compress_type = ZIP_STORED if name.endswith(".gz") else ZIP_DEFLATED
            if isinstance(payload, Path):
                with payload.open("rb") as source, z.open(entry, "w") as destination:
                    shutil.copyfileobj(source, destination, length=1024 * 1024)
            else:
                z.writestr(entry, payload)
    with ZipFile(target) as z:
        if set(z.namelist()) != set(contents):
            raise ValueError(f"Archive verification failed: {target}")
        for name, payload in contents.items():
            with z.open(name) as f:
                if stream_sha(f) != sha(payload):
                    raise ValueError(f"Archive verification failed: {target}, {name}")
    print(sha(target), target)


def track_files(inputs):
    """Read the v1 download cache without modifying its files or manifest."""
    provenance = inputs / "ucsc_hg38/provenance.csv"
    with provenance.open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    with (inputs / "annotations.csv").open(encoding="utf-8") as f:
        annotations = list(csv.DictReader(f))
    if len(rows) != len(tracks.TRACKS) or len(annotations) != len(rows):
        raise ValueError("Use the original UCSC starter inputs")
    extra, hashes = {}, {}
    for (key, table), row, annotation in zip(tracks.TRACKS.items(), rows, annotations):
        source, bed = table + ".txt.gz", table + ".bed"
        if (row["annotation"] != key or row["build"] != "GRCh38"
                or row["source"] != source or row["bed"] != bed
                or row["url"] != tracks.DATABASE + source
                or annotation != dict(annotation=key, format="bed", path="ucsc_hg38/" + bed,
                                      tissue="*", missing="zero", build="GRCh38")):
            raise ValueError(f"Unexpected UCSC metadata for {key}")
        for field, path in (("source", tracks.RAW / source), ("bed", tracks.DERIVED / bed)):
            original = provenance.parent / path.name
            hashes[path] = sha(original)
            if hashes[path] != row[field + "_sha256"]:
                raise ValueError(f"UCSC digest mismatch: {original}")
            extra[path] = original
    for path, data in ((tracks.RAW / "provenance.csv", provenance.read_bytes()),
                       (Path("annotations.csv"), tracks.annotation_manifest())):
        extra[path] = data
        hashes[path] = sha(data)
    extra["TRACK_SHA256SUMS.txt"] = tracks.checksums(tracks.DATA_DIR, hashes)
    return {(tracks.DATA_DIR / name).as_posix(): body for name, body in extra.items()}


def build(include_tracks):
    out.mkdir(exist_ok=True)
    code_files = {relative(p): p.read_bytes().replace(b"\r\n", b"\n") for p in files}
    deps = {relative(p): p.read_bytes().replace(b"\r\n", b"\n") for p in dependencies}
    # Runtime files are supplied by the existing RCC fit project. GWAS parser
    # and registries travel in the ZIP without overwriting script/analysis/.
    scripts = {p: p.read_bytes().replace(b"\r\n", b"\n") for p in helpers}
    manifest = code / "FOLLOWUP_SHA256SUMS.txt"
    checks = {name: sha(body) for name, body in {**code_files, **deps}.items()}
    # The Windows checkout can contain CRLF, while RCC receives LF throughout.
    local = {relative(p): sha(p) for p in files + dependencies + helpers}
    manifest.write_bytes(tracks.checksums(Path(), local))
    for path, body in scripts.items():
        name = relative(support / path.name)
        code_files[name] = body
        checks[name] = sha(body)
    code_files[relative(manifest)] = tracks.checksums(Path(), checks)
    if include_tracks:
        code_files.update(track_files(out / "slider_followup_inputs"))
    suffix = "" if include_tracks else "_code"
    archive(out / f"slider_followup_gwas_rcc_2026-12-17{suffix}.zip", code_files)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--with-tracks", action="store_true",
                        help="Include verified UCSC originals and BEDs from output/slider_followup_inputs")
    build(parser.parse_args().with_tracks)
