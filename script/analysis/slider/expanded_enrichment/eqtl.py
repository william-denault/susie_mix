"""Conditional replication in non-GTEx eQTL Catalogue r7 gene-expression credible sets."""
import argparse
import csv
import gzip
import hashlib
from pathlib import Path
import re
import subprocess
import tempfile


def write_csv(dest, fields, rows):
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=dest.parent, mode="w", encoding="utf8", newline="", delete=False) as f:
        w = csv.writer(f)
        w.writerow(fields.split())
        w.writerows(rows)
    Path(f.name).replace(dest)


def gene_map(path):
    symbols = {}
    with path.open(encoding='utf-8', newline='') as f:
        for row in csv.DictReader(f):
            key = row['expression_id'].split('.')[0]
            if re.fullmatch(r'ENSG[0-9]+', key):
                symbols.setdefault(key, set()).add(row['gene'])
    out = {k: next(iter(v)) for k, v in symbols.items() if len(v) == 1}
    if not out:
        raise ValueError("No stable Ensembl IDs in the scan manifest")
    return out


def run(dest, inventory=None):
    dest.mkdir(parents=True, exist_ok=True)
    if not inventory:
        inventory = dest / "eqtl_gene_map.csv"
        subprocess.run(["Rscript", "--vanilla", "-e",
            'x <- readRDS("slider_fit_npmle_unimod/current/manifest.rds"); '
            'write.csv(as.data.frame(x$genes)[c("expression_id","gene")],commandArgs(TRUE)[1],row.names=FALSE)',
            str(inventory)], check=True)
    genes = gene_map(inventory)
    src = Path("data/slider_enrichment_coloc/raw/annotations/eqtl_catalogue_r7")
    tracks, audit = [], []
    with (src / 'sources.csv').open(encoding='utf8') as f:
        sources = list(csv.DictReader(f))
    if len(sources) != 5:
        raise ValueError("Expected five independent source tracks")
    for info in sources:
        dataset, tissue = info["dataset"], info["tissue"]
        raw = src / (dataset + '.credible_sets.tsv.gz')
        if hashlib.sha256(raw.read_bytes()).hexdigest() != info["sha256"]:
            raise ValueError(f"Checksum failed for {raw}")
        pips = {}
        n = 0
        with gzip.open(raw, 'rt', encoding="utf8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                n += 1
                symbol = genes.get(r["gene_id"].split('.')[0])
                if not symbol or not re.fullmatch(r"chr([1-9]|1[0-9]|2[0-2])_[1-9]\d*_[ACGT]_[ACGT]", r["variant"]):
                    continue
                if r["variant"][-1] == r["variant"][-3]:
                    continue
                pip = float(r["pip"])
                if not 0 <= pip <= 1:
                    raise ValueError(f"Invalid PIP in {dataset}")
                key = (symbol, r["variant"] + "_b38")
                pips[key] = max(pips.get(key, 0), pip)
        if not pips:
            raise ValueError("No gene/SNV overlap with " + dataset)
        file = f"eqtl/{dataset}.csv"
        write_csv(dest / file, "gene snp value", ((g, s, p) for (g,s),p in sorted(pips.items())))
        label = "eqtl_r7_" + info["cohort"] + "_" + tissue.replace(" ", "_") + "_pip"
        tracks.append((label, tissue, "variants", file, "GRCh38", "unknown"))
        audit.append((dataset, tissue, n, len(pips), len({g for g, _ in pips})))
        print(dataset, tissue, len(pips), "unique gene–SNP rows", flush=True)
    write_csv(dest / "eqtl_coverage.csv", "dataset tissue original_rows unique_gene_snp genes", audit)
    write_csv(dest / "extra_annotations.csv", "annotation tissue format path build missing", tracks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dest", type=Path)
    parser.add_argument("--inventory", type=Path, help="Equivalent CSV for offline tests")
    args = parser.parse_args()
    run(args.dest, args.inventory)
