#!/usr/bin/env python3
"""Pan-UK Biobank EUR and authorized FinnGen R13 to GRCh38 SuSiE-RSS input tables."""
import argparse
import collections
import contextlib
import csv
import gzip
import hashlib
import http.client
import json
import math
import os
from pathlib import Path
import re
import sys
import tempfile

HERE = Path(__file__).resolve().parent
ENGINE = HERE.parent / "gwas_coloc/engine"
if not (ENGINE / "prepare_gwas_stats.py").is_file():
    ENGINE = HERE.parents[2] / "analysis_slider_npmle_unimod"
ENGINE = Path(os.environ.get("PANEL_GWAS_CODE") or ENGINE).resolve()
sys.path[:0] = [str(HERE), str(ENGINE)]
import prepare_gwas_stats as stats
import transfer

PAN_HASH = "aca8b107297992aa21edb70f106fb0641a04a9453b9fe13e9856bf12619308bf"
PAN = "https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/"
FG = "https://storage.googleapis.com/finngen-public-data-r13/summary_stats/"
CHAIN = {"url": "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz",
         "md5": "b98bdc3f4942e6b0f8b55fd830edc206"}
FINN_COLUMNS = dict(chromosome="#chrom", position="pos", other_allele="ref", effect_allele="alt",
                    beta="beta", se="sebeta", p="pval", eaf="af_alt")


def sample_size(cases, controls=None):
    if cases < 1 or (controls is not None and controls < 1):
        raise ValueError("Missing sample counts")
    return cases if controls is None else 4.0 * cases * controls / (cases + controls)


def pan_catalog():
    path = HERE / "panukb_207.tsv"
    if hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest() != PAN_HASH:
        raise ValueError("Pan-UKB panel checksum mismatch")
    with path.open(encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            binary = row["trait_type"] in ("icd10", "phecode")
            cases = int(row["n_cases_EUR"])
            controls = int(row["n_controls_EUR"]) if binary else None
            yield dict(panel="panukb", trait_id=row["trait_id"], trait=row["description"],
                       phenotype=row["phenocode"], modifier=row["modifier"], kind=row["trait_type"],
                       independent=row["in_max_independent_set"], ancestry="EUR", build="GRCh37",
                       n_cases=cases, n_controls=controls, n_fallback=sample_size(cases, controls),
                       url=PAN + row["filename"], md5=row["md5_hex"], bytes=int(row["size_in_bytes"]))


def finn_catalog(path):
    if not path:
        raise ValueError("Set FINNGEN_MANIFEST to the authorized local FinnGen R13 manifest TSV")
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        table = csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
        keys = {"phenocode", "phenotype", "num_cases", "num_controls", "path_https"}
        if (not keys.issubset(table.fieldnames or []) or len(set(table.fieldnames)) != len(table.fieldnames)):
            raise ValueError("Expected an official FinnGen R13 TSV or a row subset with its header")
        for row in table:
            code = row["phenocode"]
            if not re.fullmatch("[A-Za-z0-9_]+", code):
                raise ValueError("Unknown FinnGen endpoint syntax")
            url = FG + "finngen_R13_" + code + ".gz"
            if row["path_https"] != url:
                raise ValueError("Expected canonical DF13 paths only. No signed URLs or secrets in manifests.")
            cases, controls = int(row["num_cases"]), int(row["num_controls"])
            if cases < 1 or controls < 1:
                continue  # Binary endpoints only
            digest = row.get("md5", "").lower()
            if digest and not re.fullmatch("[0-9a-f]{32}", digest):
                raise ValueError("Invalid optional FinnGen MD5")
            yield dict(panel="finngen", trait_id="finngen_" + code.lower(), trait=row["phenotype"],
                       phenotype=code, kind="case_control", ancestry="EUR", population="Finnish",
                       build="GRCh38", n_cases=cases, n_controls=controls, columns=FINN_COLUMNS,
                       n_fallback=sample_size(cases, controls), url=url, md5=digest or None)


def catalog(panel):
    data = pan_catalog() if panel == "panukb" else finn_catalog(os.environ.get("FINNGEN_MANIFEST"))
    selection = {}
    for row in data:
        name = row["trait_id"]
        if not re.fullmatch("[a-z0-9_]+", name) or name in selection:
            raise ValueError("Duplicate or invalid trait ID")
        selection[name] = row
    if not selection:
        raise ValueError("No eligible endpoints in this panel")
    return selection


def original(root, source, supplied):
    folder = root / "raw/gwas" / source["trait_id"]
    name = source["url"].split("/")[-1]
    path, receipt = folder / name, folder / (name + ".json")
    with stats.lock(folder / (name + ".lock")):
        if receipt.exists():
            record = json.loads(receipt.read_text(encoding="utf-8"))
            if record["file"] != name or record["source"] != source:
                raise ValueError("Different source or sample counts. Preserve the existing root.")
            stats.verify_source(source, path, record)
            if supplied and stats.io_gwas.checksum(supplied) != record["sha256"]:
                raise ValueError("Staged original differs from the frozen copy")
            return path, record
        if path.exists():
            # Recover an interruption after verified rename and before receipt.
            info = stats.verify_source(source, path)
            if supplied is not None:
                if info["sha256"] != stats.io_gwas.checksum(supplied):
                    raise ValueError("Staged original differs from the existing file")
            elif not source.get("md5"):
                size, digest = transfer.retry(lambda: transfer.google_release(source))
                if info["bytes"] != size or info["md5"] != digest:
                    raise ValueError("Unverified existing file")
        else:
            info = transfer.stage_bytes(source, path, supplied, stats.digests)
        record = dict(info, file=name, url=source["url"], source=source,
                      imported=supplied is not None, recorded_utc=stats.timestamp())
        stats.io_gwas.atomic_json(receipt, record)
        return path, record


def pan_rows(source, path, out, mapper):
    """Retain signed betas for ALT from EUR only, never a trans-ancestry column."""
    cases, controls = source["n_cases"], source["n_controls"]
    names = ["chr", "pos", "ref", "alt", "beta_EUR", "se_EUR", "neglog10_pval_EUR", "low_confidence_EUR"]
    names += ["af_cases_EUR", "af_controls_EUR"] if controls else ["af_EUR"]
    total = dict.fromkeys(stats.CHROMS, 0)
    counts = collections.Counter()
    n = str(source["n_fallback"])
    with gzip.open(path, "rt", encoding="utf-8") as src, contextlib.ExitStack() as stack:
        header = src.readline().rstrip("\n").split("\t")
        if any(header.count(k) != 1 for k in names):
            raise ValueError("Missing or ambiguous ancestry-specific Pan-UKB columns")
        q = {k: header.index(k) for k in names}
        streams = {c: stack.enter_context((out / f"chr{c}.tsv").open("w", encoding="utf-8", newline=""))
                   for c in stats.CHROMS}
        for s in streams.values():
            s.write("\t".join(stats.io_gwas.FIELDS) + "\n")
        for line in src:
            counts["source_rows"] += 1
            a = line.rstrip("\n").split("\t")
            if len(a) != len(header):
                raise ValueError("Malformed Pan-UKB source row")
            if a[q["low_confidence_EUR"]].lower() != "false":
                counts["not_high_confidence_EUR"] += 1
                continue
            c, p = a[q["chr"]].removeprefix("chr"), a[q["pos"]]
            if c not in total or not p.isdigit() or int(p) < 1:
                counts["invalid_coordinate_or_non_autosome"] += 1
                continue
            ea, oa = a[q["alt"]].upper(), a[q["ref"]].upper()
            if ea not in ("A","C","G","T") or oa not in ("A","C","G","T") or ea == oa:
                counts["not_biallelic_snv"] += 1
                continue
            beta = stats.io_gwas.number(a[q["beta_EUR"]])
            se = stats.io_gwas.number(a[q["se_EUR"]])
            if not math.isfinite(beta) or not math.isfinite(se) or se <= 0:
                counts["invalid_effect"] += 1
                continue
            if controls:
                fa = stats.io_gwas.number(a[q["af_cases_EUR"]])
                fb = stats.io_gwas.number(a[q["af_controls_EUR"]])
                af = (cases*fa + controls*fb)/(cases+controls) if 0 <= fa <= 1 and 0 <= fb <= 1 else math.nan
            else:
                af = stats.io_gwas.number(a[q["af_EUR"]])
            if not 0 <= af <= 1:
                counts["invalid_eaf"] += 1
                continue
            mapped = mapper.map(c, int(p))
            if mapped is None or mapped[0] not in total:
                counts["unmapped_or_ambiguous"] += 1
                continue
            c, pos, strand = mapped
            if strand == "-":
                ea, oa = (ea+oa).translate(stats.io_gwas.COMPLEMENT)
                counts["reverse_strand"] += 1
            logp = stats.io_gwas.number(a[q["neglog10_pval_EUR"]])
            pv = 10.0**(-logp) if logp >= 0 else "NA"
            streams[c].write(f"{c}\t{pos}\t{ea}\t{oa}\t{beta}\t{se}\t{pv}\t{n}\t{af}\tNA\tNA\n")
            total[c] += 1
    return dict(counts=counts, rows_by_chr=total, header=header)


def prepare(root, source, supplied=None, chain=None, download_only=False):
    path, record = original(root, source, supplied)
    pan = source["panel"] == "panukb"
    if pan:
        chain, chain_receipt = stats.original(CHAIN, root / "raw/chains", chain)
    else:
        chain_receipt = None
        if chain:
            raise ValueError("FinnGen R13 is already in GRCh38")
    if download_only:
        return path
    name = source["trait_id"]
    sha = stats.io_gwas.checksum
    settings = dict(source=source, original=record, chain=chain_receipt, build="GRCh38",
                    code_sha256=sha(__file__), helper_sha256=sha(stats.io_gwas.__file__),
                    parser_sha256=sha(stats.__file__), transfer_sha256=sha(transfer.__file__))
    dest = root / "derived/gwas" / name
    with stats.lock(dest.parent / (name + ".lock")):
        if dest.exists():
            meta = dest / "metadata.json"
            if (dest / "READY").read_text().strip() != sha(meta):
                raise ValueError("Derived metadata checksum mismatch")
            old = json.loads(meta.read_text(encoding="utf-8"))
            if old["settings"] != settings:
                raise ValueError("Different inputs. Preserve the existing data root.")
            for c in stats.CHROMS:
                if old["sha256_by_chr"][c] != sha(dest / f"chr{c}.tsv"):
                    raise ValueError(f"Edited chromosome table for {name} chr{c}")
            return dest
        with tempfile.TemporaryDirectory(prefix=name+".stage-", dir=dest.parent) as tmp:
            out = Path(tmp) / name
            out.mkdir()
            if pan:
                mapper = stats.io_gwas.ChainMap(chain, stats.ALL_AUTOSOMES)
                result = pan_rows(source, path, out, mapper)
            else:
                result = stats.harmonize(source, path, out, None)
            if not all(result["rows_by_chr"].values()) or result["counts"].get("malformed"):
                raise ValueError("Expected a well-formed release with usable variants on all 22 autosomes")
            result.update(settings=settings, prepared_utc=stats.timestamp(),
                          sha256_by_chr={c: sha(out / f"chr{c}.tsv") for c in stats.CHROMS})
            stats.io_gwas.atomic_json(out / "metadata.json", result)
            (out / "READY").write_text(sha(out / "metadata.json")+"\n", encoding="ascii")
            out.rename(dest)
            print(name, dict(result["counts"]), result["rows_by_chr"], flush=True)
    return dest


def main():
    os.umask(0o077)
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--panel", required=True, choices=["panukb", "finngen"])
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument("--list", action="store_true")
    group.add_argument("--details", action="store_true")
    group.add_argument("--trait")
    p.add_argument("--root", type=Path)
    p.add_argument("--original", type=Path)
    p.add_argument("--chain", type=Path)
    p.add_argument("--download-only", action="store_true")
    args = p.parse_args()
    try:
        sources = catalog(args.panel)
        if args.list:
            print("\n".join(sources))
            return
        if args.details:
            fields = ["trait_id", "trait", "phenotype", "kind", "build", "ancestry", "n_cases",
                      "n_controls", "n_fallback", "bytes", "independent", "modifier"]
            w = csv.DictWriter(sys.stdout, fields, delimiter="\t", extrasaction="ignore", lineterminator="\n")
            w.writeheader()
            w.writerows(sources.values())
            return
        if not args.root or args.trait not in sources:
            p.error("Provide --root DIR and a --trait in this panel")
        source = sources[args.trait]
        folder = os.environ.get(args.panel.upper()+"_DIR")
        supplied = args.original
        if folder and not supplied:
            supplied = Path(folder) / source["url"].split("/")[-1]
        print(prepare(args.root.resolve(), source, supplied, args.chain, args.download_only))
    except (OSError, ValueError, EOFError, http.client.HTTPException, csv.Error) as exc:
        p.exit(1, f"{args.panel}: {exc}\n")


if __name__ == "__main__":
    main()
