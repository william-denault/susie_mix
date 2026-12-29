"""Offline feasibility audit for the GTEx manuscript. Run from susie_mix with Python 3.9+."""
import argparse
import csv
import gzip
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

SUPPORT = Path("script/analysis_slider_npmle_unimod/gwas_support")
sys.path.insert(0, str(SUPPORT.resolve()))
from download_coloc_gwas import ChainMap, Regions, COMPLEMENT, checksum

RAW = Path("data/slider_enrichment_coloc/raw")
CHAIN = RAW / "chains/hg19ToHg38.over.chain.gz"
META = RAW / "annotations/mpra/zenodo_15297965/mpra_meta.txt.gz"
CHANGED = Path("enrichment/comparison/lead_dnase_65958480_02/changed.csv")
OLD = Path("slider_fit_npmle_unimod/summaries/followup/both/94cfcce881b98d68571164dbf11a29c1/purity_gt_0.5")
COLOC = OLD / "coloc_pairs.csv"
PAIRS = OLD / "enrichment_pairs.csv"


def rows(path):
    with path.open(encoding="utf-8", newline="") as handle:
        yield from csv.DictReader(handle)


def assay_coverage():
    if (checksum(META) != "7299f3d67e955ef526a26f20ac93477f247d027e2c117cdda81c81b7c7cb15c9" or
            checksum(CHAIN, "md5") != "b98bdc3f4942e6b0f8b55fd830edc206"):
        raise ValueError("Unrecognized public inputs")
    chain = ChainMap(CHAIN, Regions([dict(chromosome=i, start=1, end=300000000) for i in range(1, 23)]))
    target = {}
    seen = set()
    with gzip.open(META, "rt", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            # Different study arms can have different MPRA results for the same SNP.
            if row["cohort"] != "GTEx":
                continue
            assert row["variant"] not in seen
            seen.add(row["variant"])
            chrom, pos, ref, alt = row["variant"].split(":")
            if (len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT" or
                    row["log2Skew_meta"] in ("NA", "") or not math.isfinite(float(row["log2Skew_meta"]))):
                continue
            loc = chain.map(chrom.removeprefix("chr"), int(pos))
            if not loc or loc[0] not in {str(i) for i in range(1, 23)}:
                continue
            chrom, pos, strand = loc
            if strand == "-":
                ref, alt = (ref + alt).translate(COMPLEMENT)
            key = f"chr{chrom}_{pos}_{ref}_{alt}_b38"
            assert key not in target and row["emVar_meta"] in ("TRUE", "FALSE")
            target[key] = int(row["emVar_meta"] == "TRUE")
    assert len(seen) == 148805
    return target


def paired_results(values):
    # Cluster the paired mean by the manuscript's 1 Mb TSS block.
    n = len(values)
    est = sum(d for _, d in values) / n
    scores = defaultdict(float)
    for locus, delta in values:
        scores[locus] += delta - est
    g = len(scores)
    se = math.sqrt(g / (g-1) * sum(x*x for x in scores.values())) / n
    return dict(blocks=g, difference_pp=100*est, low95_pp=100*(est-1.96*se),
                high95_pp=100*(est+1.96*se))


def mpra_pilot(assay):
    changed = list(rows(CHANGED))
    ref = {}
    prior_mpra = Counter()
    for r in rows(PAIRS):
        if r["changed_lead"] != "TRUE":
            continue
        key = tuple(r[k] for k in ("method", "gene", "tissue", "slider_cs", "additive_cs"))
        if r["annotation"] == "dnase_cluster_pooled":
            assert key not in ref
            ref[key] = r["additive_lead_snp"], r["slider_lead_snp"]
        if r["annotation"] in ("mpra_k562_tier1", "mpra_hepg2_tier1"):
            if all(r[k+"_lead_A"] not in ("NA", "") for k in ("additive", "slider")):
                prior_mpra[r["method"]] += 1
    assert len(changed) == len(ref) and prior_mpra["npmle"] == 3
    for method, expected in (("npmle", 875), ("unimodal", 865)):
        pairs = [r for r in changed if r["method"] == method]
        assert len(pairs) == expected
        counts = Counter()
        tested = []
        for row in pairs:
            key = tuple(row[k] for k in ("method", "gene", "tissue", "slider_cs", "additive_cs"))
            a, s = ref.pop(key)
            assert a != s and row["untied"] == "TRUE"
            assert all(row[k+"_lead"].rsplit("_", 1)[0] == x for k, x in (("additive", a), ("slider", s)))
            counts[(a in assay, s in assay)] += 1
            if a in assay and s in assay:
                tested.append((row, assay[a], assay[s]))
        yield dict(method=method, changed=len(pairs), prior_blood_liver_both=prior_mpra[method],
                   neither=counts[False, False], additive_only=counts[True, False],
                   slider_only=counts[False, True], both=len(tested),
                   genes=len({r["gene"] for r, _, _ in tested}),
                   cs_lfsr_lt05=sum(float(r["cs_lfsr"]) < .05 for r, _, _ in tested),
                   cs_lfsr_lt10=sum(float(r["cs_lfsr"]) < .10 for r, _, _ in tested),
                   slider_only_flag=sum(s > a for _, a, s in tested),
                   additive_only_flag=sum(s < a for _, a, s in tested),
                   both_flag=sum(a*s for _, a, s in tested),
                   **paired_results([(r["locus"], s-a) for r, a, s in tested]))
    assert not ref


def coloc_pilot():
    matched = defaultdict(dict)
    for row in rows(COLOC):
        if row["method"] == "npmle" and row["class"] == "shared":
            key = tuple(row[k] for k in ("trait", "gene", "tissue", "signal", "pair"))
            assert row["model"] not in matched[key]
            matched[key][row["model"]] = row
    assert len(matched) == 23041
    for trait in ["all", *sorted({k[0] for k in matched})]:
        pairs = [pair for key, pair in matched.items() if trait in ("all", key[0])]
        status = Counter()
        ok = []
        for pair in pairs:
            a, s = pair["additive"], pair["slider"]
            assert a["locus"] == s["locus"] and a["n_common"] == s["n_common"]
            statuses = {a["status"], s["status"]}
            if statuses == {"ok"}:
                ok.append((a,s))
            elif statuses == {"low_gwas_mass"}:
                status["low_gwas"] += 1
            else:
                assert "low_eqtl_mass" in statuses and statuses <= {"low_eqtl_mass", "ok"}
                status["low_eqtl"] += 1
        for p12 in (1e-5, 5e-6, 1e-6):
            # Only the H4 weight is rescaled. Conditional SNP ranks stay fixed.
            def supported(r):
                p = float(r["H4"])
                h4 = (p12/1e-5)*p
                return h4 / (1-p+h4) >= .8
            both = [(a,s) for a,s in ok if supported(a) and supported(s)]
            unique = [(a,s) for a,s in both if a["n_top"] == s["n_top"] == "1"]
            yield dict(trait=trait, p12=p12, pairs=len(pairs), low_gwas=status["low_gwas"],
                       low_eqtl=status["low_eqtl"], assessable=len(ok), supported=len(both),
                       unique_tops=len(unique), unique_top_blocks=len({a["locus"] for a,_ in unique}),
                       eqtl_lead_changes=sum(s["changed_lead"] == "TRUE" for _,s in unique),
                       switches=sum(a["top_snp"] != s["top_snp"] for a,s in unique))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dest", type=Path)
    out = parser.parse_args().dest
    if out.exists():
        parser.error("Choose an unused output directory")
    assay = assay_coverage()
    tables = {"mpra": list(mpra_pilot(assay)), "coloc": list(coloc_pilot())}
    assert all(r["low_gwas"] + r["low_eqtl"] + r["assessable"] == r["pairs"] for r in tables["coloc"])
    assert all(r["neither"]+r["additive_only"]+r["slider_only"]+r["both"] == r["changed"] for r in tables["mpra"])
    out.mkdir(parents=True)
    for name, data in tables.items():
        with (out / (name + ".csv")).open("w", newline="", encoding="utf-8") as handle:
            w = csv.DictWriter(handle, fieldnames=list(data[0]))
            w.writeheader()
            w.writerows(data)
    sources = [Path("script/analysis/slider/scale_pilot.py"), SUPPORT / "download_coloc_gwas.py",
               META, CHAIN, CHANGED, PAIRS, COLOC]
    manifest = dict(python=sys.version, assay="GTEx arm, meta-analysis across cell lines",
                    scope="Purity >0.5, all convergence states, exploratory feasibility",
                    mpra_source="https://doi.org/10.5281/zenodo.15297965",
                    zip_member="data_preprocess.zip/data/preprocess/mpra_meta.txt.gz",
                    chain_source="https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz",
                    autosomal_mapped_assay_snvs=len(assay),
                    sha256={p.as_posix(): checksum(p) for p in sources})
    (out/"sources.json").write_text(json.dumps(manifest, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
