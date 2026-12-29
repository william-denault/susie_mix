#!/usr/bin/env python3
"""Extract the frozen EUR panel from the public Pan-UK Biobank phenotype manifest."""
import argparse
import csv
import gzip
import hashlib
from pathlib import Path
import re

URL = "https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_release/phenotype_manifest.tsv.bgz"
MANIFEST_SHA256 = "58343c50b06be5cee7a56a1d1a38c30065aa4321a8d8e6b3471d971e0a5b812c"
COLUMNS = ("trait_id", "trait_type", "phenocode", "description", "modifier", "n_cases_EUR",
           "n_controls_EUR", "in_max_independent_set", "filename", "md5_hex", "size_in_bytes")


def extract(path, output):
    if hashlib.sha256(path.read_bytes()).hexdigest() != MANIFEST_SHA256:
        raise ValueError("Different upstream phenotype manifest. Review the new release separately.")
    selected = []
    with gzip.open(path, "rt", newline="", encoding="utf-8") as src:
        for row in csv.DictReader(src, delimiter="\t", quoting=csv.QUOTE_NONE):
            kind = row["trait_type"]
            if (row["pheno_sex"] != "both_sexes" or row["phenotype_qc_EUR"] != "PASS"
                    or kind not in ("biomarkers", "continuous", "icd10", "phecode")):
                continue
            if kind == "continuous" and row["modifier"] not in ("irnt", "combined_medadj_irnt", "medadj_irnt"):
                continue
            if row["aws_path"] != "s3://pan-ukb-us-east-1/sumstats_flat_files/" + row["filename"]:
                raise ValueError("Unexpected Pan-UKB bucket path")
            row["trait_id"] = "panukb_" + kind + "_" + re.sub("[^a-z0-9_]", "_", row["phenocode"].lower())
            selected.append(row)
    if len(selected) != 207 or len({r["trait_id"] for r in selected}) != len(selected):
        raise ValueError("Expected exactly 207 unique IDs")
    with output.open("x", newline="", encoding="utf-8") as f:
        table = csv.DictWriter(f, fieldnames=COLUMNS, extrasaction="ignore", delimiter="\t", lineterminator="\n")
        table.writeheader()
        table.writerows(selected)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, epilog="Download the original from " + URL)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("new_tsv", type=Path)
    args = parser.parse_args()
    extract(args.manifest, args.new_tsv)
