"""Compare GTEx lead positions within the archived case review, without fitting.

Run from the project root with Python 3.10+ and two review IDs, for example
python -B script/analysis/case_studies/lead_distances.py gtex_cases_65958480_01 gtex_leads_65958480_01

One output row per input Slider set. A sole retained additive set serves as
a positional reference for every Slider lead in the region. With several
retained additive sets use only the assigned partner. The matched flag
identifies a one-to-one high-purity assignment. An additional lead at a
distance from the sole additive lead need not be a shift of that signal.
"""
import argparse
import csv
from collections import Counter, defaultdict
from hashlib import sha256
from math import isclose
from pathlib import Path
import platform
import re
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parents[3]
SUM = ROOT / "summary/analysis"
COMPARE = ROOT / "enrichment/comparison"
SCAN = "e1997c7d83caa2c6e82a0fcef191cbf6"
MEMBERS = (COMPARE / "mix18_followup" / SCAN /
           "20261225T224609_2437963/tables/cs/cs_membership.csv")
MASK = COMPARE / "mix18_segdup" / SCAN / "tables/cs_mask.csv"
BASE = ROOT / "slider_fit_npmle_unimod/summaries"
KEEP = ("method gene tissue case_id cs additive slider paper_class lead_snp "
        "lead_tied lead_pip n_snps purity").split()
FIELDS = KEEP + (
    "tss strand slider_tss_bp add_cs add_snp add_tied add_pip add_size "
    "add_purity add_tss_bp gap_bp matched overlap n_intersection jaccard "
    "additive_lead_in_slider slider_lead_in_additive low_cs low_snp low_tied "
    "low_pip low_size low_purity low_tss_bp low_gap_bp low_n_intersection "
    "low_jaccard low_assigned n_low_overlaps low_additive_lead_in_slider "
    "slider_lead_in_low").split()


def boolean(condition):
    return "TRUE" if condition else "FALSE"


def variant(snp):
    chromosome, bp, ref, alt, build, counted = snp.split("_")
    assert build == "b38" and counted in (ref, alt)
    return chromosome, int(bp)


def tss_distance(snp, tss):
    return abs(variant(snp)[1] - int(tss)) if tss else ""


def ident(r):
    return r["gene"], r["tissue"]


def key(r):
    return r["method"], *ident(r), r["cs"]


def read(path, files):
    files.add(path)
    with path.open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            yield row


def digest(path):
    h = sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def write(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def compare(a, s, record):
    """Check each reported distance and overlap against the actual lead IDs and sets."""
    ca, pa = variant(a["lead_snp"])
    cs, ps = variant(s["lead_snp"])
    assert ca == cs
    aset, sset = a["members"], s["members"]
    intersection = len(aset & sset)
    jaccard = intersection / len(aset | sset)
    assert abs(pa - ps) == int(record["lead_distance_bp"])
    assert intersection == int(record["n_intersection"])
    assert isclose(jaccard, float(record["jaccard"]))
    assert boolean(a["lead_snp"] in sset) == record["additive_lead_in_slider"]
    assert boolean(s["lead_snp"] in aset) == record["slider_lead_in_additive"]
    return abs(pa - ps)


def add_reference(out, a, s, pair, tied, low=False):
    prefix = "low_" if low else "add_"
    for target, origin in (("cs", "cs"), ("snp", "lead_snp"), ("pip", "lead_pip"),
                           ("size", "n_snps"), ("purity", "purity")):
        out[prefix + target] = a[origin]
    out[prefix + "tied"] = tied
    out[prefix + "tss_bp"] = tss_distance(a["lead_snp"], out["tss"])
    for field in ("n_intersection", "jaccard", "additive_lead_in_slider"):
        out[("low_" if low else "") + field] = pair[field]
    out["slider_lead_in_low" if low else "slider_lead_in_additive"] = pair["slider_lead_in_additive"]
    out["low_gap_bp" if low else "gap_bp"] = compare(a, s, pair)
    if not low:
        out["overlap"] = boolean(int(pair["n_intersection"]) > 0)
        assert pair["matched"] == out["matched"]


def process(prior, cases, membership, mask, files):
    src = BASE / prior / "vs_susie1.0"
    regions = {ident(r) for r in cases}

    def subset(name):
        for row in read(src / ("agreement_" + name + ".csv"), files):
            if ident(row) in regions:
                yield row

    counts = {ident(r): r for r in subset("counts_by_gene_tissue")}
    assert counts.keys() == regions
    leads = {(ident(r), r["model"], r["cs"]): r for r in subset("all_cs_tss_leads")}
    sets, high = {}, defaultdict(list)
    for r in subset("cs"):
        region = ident(r)
        if counts[region]["status"] != "comparable":
            continue
        k = (region, r["model"], r["cs"])
        assert k not in sets and r["lead_snp"] == leads[k]["lead_snp"]
        r["members"] = set(r["members"].split(";"))
        assert len(r["members"]) == int(r["n_snps"]) and r["lead_snp"] in r["members"]
        sets[k] = r
        if float(r["purity"]) > .5:
            tss = counts[region]["tss"]
            if tss != "NA":
                assert tss_distance(r["lead_snp"], tss) == int(leads[k]["tss_absolute_bp"])
            if r["model"] == "additive":
                high[region].append(r["cs"])
                assert mask[region, r["cs"]]["lead"] == r["lead_snp"]
    pairs = defaultdict(dict)
    for p in subset("overlap_pairs"):
        lookup = pairs[ident(p), p["slider_cs"]]
        assert p["additive_cs"] not in lookup
        lookup[p["additive_cs"]] = p

    for r in cases:
        region, cs = ident(r), r["cs"]
        info = counts[region]
        out = {field: r[field] for field in KEEP}
        out["tss"] = "" if info["tss"] == "NA" else info["tss"]
        out["strand"] = "" if info["strand"] == "NA" else info["strand"]
        out["slider_tss_bp"] = tss_distance(r["lead_snp"], out["tss"])
        if not r["additive"]:
            assert info["status"] != "comparable" and key(r) not in membership
            yield out
            continue
        assert info["status"] == "comparable" and len(high[region]) == int(r["additive"])
        s = sets[region, "slider", cs]
        assert s["lead_snp"] == r["lead_snp"] and s["n_snps"] == r["n_snps"]
        assert isclose(float(s["lead_pip"]), float(r["lead_pip"]))
        meta = membership[key(r)]
        assert meta["lead_tied"] == r["lead_tied"] and meta["paper_class"] == r["paper_class"]
        lookup = pairs[region, cs]
        matched = meta["additive_cs"] != "NA"
        out["matched"] = boolean(matched)
        if matched or len(high[region]) == 1:
            ref = meta["additive_cs"] if matched else high[region][0]
            assert ref in high[region]
            tied = mask[region, ref]["lead_tied"]
            if matched:
                assert tied == meta["additive_lead_tied"]
            add_reference(out, sets[region, "additive", ref], s, lookup[ref], tied)
            if r["gap_bp"]:
                assert out["gap_bp"] == int(r["gap_bp"]) and out["add_snp"] == r["add_snp"]

        # Keep the archived one-to-one precursor when available. For unmatched
        # Slider sets, report the strongest remaining low-purity overlap separately.
        if not matched:
            low = [p for p in lookup.values()
                   if float(p["additive_purity"]) <= .5 and int(p["n_intersection"]) > 0]
            assert boolean(bool(low)) == meta["low_purity_overlap"]
            out["n_low_overlaps"] = len(low)
            if low:
                assigned = meta["old_additive_cs"] != "NA"
                p = (lookup[meta["old_additive_cs"]] if assigned else
                     max(low, key=lambda x: (float(x["jaccard"]), int(x["n_intersection"]))))
                assert p in low and p["matched"] == boolean(assigned)
                out["low_assigned"] = p["matched"]
                tied = meta["old_additive_tied"] if assigned else ""
                add_reference(out, sets[region, "additive", p["additive_cs"]], s, p, tied, low=True)
        yield out


def main(case_id, result_id):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    if not all(re.fullmatch(r"[a-z0-9_]+", k) for k in (case_id, result_id)):
        raise ValueError("Use plain run identifiers.")
    dest = SUM / result_id
    if dest.exists():
        raise FileExistsError("Choose a fresh result ID.")
    files = {Path(__file__).resolve()}
    csv.field_size_limit(100_000_000)
    cases = list(read(SUM / case_id / "sets.csv", files))
    keys = {key(r) for r in cases}
    assert len(keys) == len(cases)
    meta = {key(r): r for r in read(MEMBERS, files) if key(r) in keys}
    mask = {(ident(r), r["cs"]): r for r in read(MASK, files) if r["model"] == "additive"}
    result = []
    for prior in ("npmle", "unimodal"):
        selected = [r for r in cases if r["method"] == prior]
        rows = list(process(prior, selected, meta, mask, files))
        print(prior, len(rows), "Slider sets.", Counter(
            (r["additive"], r["slider"], r.get("matched")) for r in rows
            if r["additive"] == "1" and r["slider"] in ("1", "2")))
        result.extend(rows)
    assert len(result) == len(cases) and {key(r) for r in result} == keys
    assert sum(r.get("matched") == "TRUE" for r in result) == 2883
    assert sum("low_gap_bp" in r for r in result) == 122
    check = {key(r): r for r in result}
    m = check["npmle", "MYLK4", "Lung", "L2"]
    assert m["gap_bp"] == 112591 and m["low_gap_bp"] == 0 and m["matched"] == "FALSE"
    assert check["npmle", "CEP192", "Colon", "L1"]["gap_bp"] == 107204
    assert "gap_bp" not in check["npmle", "SLC37A3", "Colon", "L1"]
    with TemporaryDirectory(dir=SUM) as tmp:
        staged = Path(tmp) / result_id
        staged.mkdir()
        target = staged / "lead_distances.csv"
        write(target, FIELDS, result)
        write(staged / "sources.csv", ["path", "sha256"],
              (dict(path=p.relative_to(ROOT).as_posix(), sha256=digest(p)) for p in sorted(files)))
        (staged / "run.txt").write_text(
            f"Python {platform.python_version()}\n"
            f"python -B script/analysis/case_studies/lead_distances.py {case_id} {result_id}\n"
            f"{len(result)} rows, {len(meta)} with comparable SuSiE 1.0 results\n"
            f"{digest(target)}  lead_distances.csv\n", encoding="utf-8")
        staged.rename(dest)
    print(dest)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case_id")
    parser.add_argument("result_id")
    args = parser.parse_args()
    main(args.case_id, args.result_id)
