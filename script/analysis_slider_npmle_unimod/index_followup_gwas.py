#!/usr/bin/env python3
"""Index frozen GWAS SuSiE evidence for the Slider follow-up, with no eQTL selection."""
import argparse
import csv
import io
from pathlib import Path


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f)


def identifier(row, field):
    value = row.get(field)
    if not value or not value.strip() or value == "NA":
        raise ValueError(f"Missing {field} in upstream metadata")
    return value


def render_csv(columns, rows):
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=columns.split(), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode("utf-8")


def build_index(analysis, output):
    analysis = Path(analysis).resolve(strict=True)
    output = Path(output)
    cases = {}
    for row in read_csv(analysis.parent / "cases.csv"):
        case = identifier(row, "case_id")
        if case in cases:
            raise ValueError(f"Duplicate case {case}")
        cases[case] = identifier(row, "gene")

    widths = {}
    regions = analysis.parent / "regions.csv"
    if regions.is_file():
        for row in read_csv(regions):
            case = identifier(row, "case_id")
            start, end = float(row["start"]), float(row["end"])
            if (case in widths or not start.is_integer() or not end.is_integer()
                    or not 1 <= start <= end):
                raise ValueError(f"Invalid or duplicate region for {case}")
            widths[case] = int(end - start + 1)

    attempts = {}
    audit = analysis / "audit.csv"
    if audit.is_file():
        for row in read_csv(audit):
            if row["mode"] != "susie":
                continue
            key = identifier(row, "trait_id"), identifier(row, "case_id")
            if key in attempts:
                raise ValueError(f"Duplicate SuSiE audit record for {key}")
            attempts[key] = row
    files = {(p.parents[2].name, p.parents[1].name): p
             for p in analysis.glob("*/*/susie/gwas_bfs.rds") if p.is_file()}
    keys = set(files) | set(attempts)
    unknown = {case for _, case in keys} - cases.keys()
    if unknown:
        raise ValueError(f"GWAS case absent from cases.csv: {min(unknown)}")

    # The earlier run saved GWAS BFs before pairing against EM. An unassessed
    # EM pair can therefore still have usable GWAS evidence. The R loader
    # validates the contents. Selection never reads old eQTL or coloc scores.
    manifest, records, selected = [], [], set()
    ordered = sorted(keys, key=lambda k: (cases[k[1]], k[0], -widths.get(k[1], 0), k[1]))
    for trait, case in ordered:
        gene = cases[case]
        source = files.get((trait, case))
        previous = attempts.get((trait, case), {})
        if not source:
            decision = "no_bf"
        elif not source.stat().st_size:
            decision = "empty_file"
        elif (gene, trait) in selected:
            decision = "alternate"
        else:
            decision = "selected"
            selected.add((gene, trait))
            manifest.append(dict(gene=gene, trait=trait, format="em_susie",
                                 path=str(source), build="GRCh38"))
        records.append(dict(gene=gene, trait=trait, case_id=case, width_bp=widths.get(case),
                            decision=decision, path=str(source) if source else "",
                            upstream_status=previous.get("status"), detail=previous.get("detail")))
    output.mkdir(parents=True, exist_ok=True)
    outputs = {output / "gwas_index_audit.csv": render_csv(
        "gene trait case_id width_bp decision path upstream_status detail", records)}
    if manifest:
        outputs[output / "gwas.csv"] = render_csv("gene trait format path build", manifest)
    for path, data in outputs.items():
        if path.exists() and path.read_bytes() != data:
            raise FileExistsError(f"Different {path} already exists. Use a new input directory.")
    for path, data in outputs.items():
        if not path.exists():
            with path.open("xb") as f:
                f.write(data)
    if not manifest:
        raise ValueError("No nonempty GWAS SuSiE BF files. Inspect gwas_index_audit.csv.")
    return len(manifest)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("analysis", type=Path, help="frozen analysis_* directory")
    parser.add_argument("output", type=Path, help="follow-up input directory")
    args = parser.parse_args()
    try:
        count = build_index(args.analysis, args.output)
    except (OSError, ValueError, KeyError, csv.Error) as error:
        parser.error(str(error))
    print(f"Indexed {count} gene-trait pairs in {args.output / 'gwas.csv'}")
