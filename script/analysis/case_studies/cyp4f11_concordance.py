"""Compare the same three CYP4F11 SNPs in the 27 archived GTEx tissue scans.

Run from susie_mix with Python 3.8+ and a fresh numeric suffix, e.g.
python script/analysis/case_studies/cyp4f11_concordance.py 02
"""
import csv
import hashlib
import itertools
import math
import sys
from pathlib import Path


PREVIOUS = Path("summary/analysis/cyp4f11_65958480_01")
SCAN = "e1997c7d83caa2c6e82a0fcef191cbf6"
CALLS = (Path("enrichment/comparison/mix18_followup") / SCAN /
         "20261225T224609_2437963/tables/cs/cs_membership.csv")
SNP_TABLE = Path("summary/susie_mix/iteration_018_snp") / SCAN / "tables/snps.csv"
PRIORS = ("npmle", "unimodal")
MODELS = ("additive",) + PRIORS
PRIMARY = "chr19_15934939_G_A_b38_G"
LEAD = "chr19_15917047_A_T_b38_A"
PARTNER = "chr19_15941423_C_T_b38_C"
PAIR = {LEAD, PARTNER}


def read(path, gene_only=True):
    # As in cyp4f11.R, large tables contain one record per physical line.
    with path.open(encoding="utf-8-sig", newline="") as f:
        rows = f if not gene_only else itertools.chain([next(f)], (s for s in f if "CYP4F11" in s))
        return [r for r in csv.DictReader(rows) if not gene_only or r["gene"] == "CYP4F11"]


def index(rows, *fields):
    result = {}
    for row in rows:
        key = tuple(row[k] for k in fields)
        if key in result:
            raise ValueError(f"Duplicate {key}")
        result[key] = row
    return result


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for part in iter(lambda: f.read(2**20), b""):
            h.update(part)
    return h.hexdigest()


def save(path, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main(suffix):
    if not suffix.isdigit() or not __debug__:
        raise ValueError("Use a fresh numeric suffix and keep Python assertions enabled.")
    out = Path("summary/analysis") / f"cyp4f11_concordance_65958480_{suffix}"
    if out.exists():
        raise FileExistsError(out)
    inputs = [PREVIOUS / s for s in ("sets.csv", "shared_lead.csv", "focus.csv")]
    rows, leads, focus = [read(p, False) for p in inputs]
    sets = index([r for r in rows if r["model"] in MODELS], "model", "tissue", "cs")
    beta = {r["tissue"]: r["npmle_beta"] for r in leads if r["method"] == "npmle"}
    lbfs = index(focus, "model", "tissue", "cs")
    inputs.extend([CALLS, SNP_TABLE])
    calls = index(read(CALLS), "method", "tissue", "cs")
    additive = index(read(SNP_TABLE), "tissue", "snp")
    counts, members = {}, {}
    for m in PRIORS:
        base = Path("slider_fit_npmle_unimod/summaries") / m / "vs_susie1.0"
        inputs.extend([base / "agreement_counts_by_gene_tissue.csv",
                       base / "plot/multi_tissue_slider/high_purity_members.csv"])
        counts[m] = index(read(inputs[-2]), "tissue")
        members.update(index(read(inputs[-1]), "method", "tissue", "cs", "snp"))

    tissues = sorted(t for t, in counts["npmle"])
    assert len(tissues) == 27 and counts["npmle"].keys() == counts["unimodal"].keys()
    assert set(calls) == {k for k in sets if k[0] in PRIORS}
    snps = {k: set(r["members"].split(";")) for k, r in sets.items()}
    assert all(k[1] in tissues and len(s) == int(sets[k]["n_snps"]) and
               sets[k]["lead_snp"] in s for k, s in snps.items())
    adrenal = {m: snps[m, "Adrenal Gland", "L2"] for m in PRIORS}
    for m in PRIORS:
        assert snps[m, "Thyroid", "L3"] == PAIR < adrenal[m]
        assert sets[m, "Thyroid", "L3"]["lead_snp"] == sets[m, "Adrenal Gland", "L2"]["lead_snp"] == LEAD
        five = [s for (model, _, _), s in snps.items() if model == m and s & PAIR]
        assert len(five) == 5 and set.intersection(*five) == {PARTNER}
        assert snps[m, "Small Intestine", "L1"] < snps["additive", "Small Intestine", "L1"]

    # Count every reported set before applying the strict purity threshold.
    # Component numbers are local to a fit. Use exact SNP IDs to match sets.
    tissue_rows, primary, secondary = [], [], []
    for t in tissues:
        n = int(counts["npmle"][t,]["n_slider"])
        summary = dict(tissue=t, donors=n, common_snps=counts["npmle"][t,]["n_common_snps"])
        for m in MODELS:
            ref = "npmle" if m == "additive" else m
            c = counts[ref][t,]
            assert c["status"] == "comparable" and c["sample_check"] == "counts_match_ids_unavailable"
            assert n == int(c["n_slider"]) == int(c["n_additive"])
            assert c["n_common_snps"] == summary["common_snps"]
            keys = [k for k in sets if k[:2] == (m, t)]
            assert len(keys) == int(c["n_cs_additive" if m == "additive" else "n_cs_slider"])
            summary[m+"_sets"] = len(keys)
            summary[m+"_high_purity"] = sum(float(sets[k]["purity"]) > .5 for k in keys)
            for label, target in (("primary", PRIMARY), ("secondary_lead", LEAD), ("partner", PARTNER)):
                hits = [k for k in keys if target in snps[k]]
                assert len(hits) <= 1
                summary[m+"_"+label] = ("no_set" if not keys else "outside" if not hits else
                                         "lead" if sets[hits[0]]["lead_snp"] == target else "member")
            if m in PRIORS:
                summary[m+"_2delta_ell"] = c["likelihood_difference"]
            for k in keys:
                s, r, cs = snps[k], sets[k], calls.get(k, {})
                if m in PRIORS:
                    assert cs["lead_snp"] == r["lead_snp"].rsplit("_", 1)[0]
                info = dict(tissue=t, donors=n, model=m, cs=k[2], lead=r["lead_snp"],
                            lead_pip=r["lead_pip"], size=len(s), purity=r["purity"],
                            high_purity=float(r["purity"]) > .5, n_dup=r["n_dup"],
                            cs_delta=cs.get("cs_delta_mean"), cs_lfsr=cs.get("cs_lfsr"),
                            component_lbf=lbfs.get(k, {}).get("component_lbf"))

                def evidence(snp):
                    if snp not in s:
                        return dict(status="outside")
                    if m == "additive":
                        value = additive.get((t, snp), {}).get("additive_pip")
                        if snp == r["lead_snp"]:
                            value = r["lead_pip"]
                        return dict(status="member", pip=value)
                    record = members[k + (snp,)]
                    assert sum(int(record[f"n{i}"]) for i in range(3)) == n
                    if snp == r["lead_snp"]:
                        assert math.isclose(float(record["pip"]), float(r["lead_pip"]), abs_tol=1e-7)
                    return {a: None if b == "NA" else b for a, b in record.items()}

                if PRIMARY in s:
                    p = evidence(PRIMARY)
                    primary.append(dict(**info, primary_is_lead=PRIMARY == r["lead_snp"],
                                        primary_pip=p.get("pip"), n0=p.get("n0"), n1=p.get("n1"),
                                        n2=p.get("n2"), beta=beta[t] if m == "npmle" else None,
                                        delta=p.get("delta_mean"), lfsr=p.get("lfsr")))
                if s & PAIR:
                    a = adrenal[ref]
                    q = dict(**info, thyroid_shared=len(s & PAIR), adrenal_reference=ref,
                             adrenal_shared=len(s & a), adrenal_jaccard=len(s & a)/len(s | a))
                    for snp in (LEAD, PARTNER):
                        ev = evidence(snp)
                        for col in ("status", "pip", "alpha", "n2", "delta_mean", "lfsr"):
                            q[snp.split("_")[1]+"_"+col] = ev.get(col)
                    secondary.append(q)
        tissue_rows.append(summary)

    for m, expected in zip(PRIORS, (13, 14)):
        p = [q for q in primary if q["model"] == m]
        assert len(p) == 20 and all(q["primary_is_lead"] and float(q["delta"]) < 0 for q in p)
        assert sum(float(q["lfsr"]) < .05 for q in p) == expected
        assert sum(float(q["cs_lfsr"]) < .05 for q in p) == expected
        q = [x for x in secondary if x["model"] == m]
        assert all(float(x["cs_lfsr"]) >= .10 and x["n_dup"] == "0" for x in q)
    assert len(beta) == 20 and all(float(v) < 0 for v in beta.values())
    assert len(secondary) == 13
    out.mkdir()
    save(out / "tissues.csv", tissue_rows)
    save(out / "primary.csv", primary)
    save(out / "secondary.csv", secondary)
    files = [Path(__file__).resolve().relative_to(Path.cwd())] + inputs
    notes = f"""# CYP4F11 across tissues

Run `python script/analysis/case_studies/cyp4f11_concordance.py {suffix}` from the repository root.
Regenerate to a fresh numeric suffix. Python {sys.version.split()[0]}, standard library only.
This extends `{PREVIOUS}` using the same GRCh38 SNP identifiers and counted alleles.

- `tissues.csv` includes all 27 comparable regions. Donor counts matched across methods, donor IDs unavailable for comparison.
  Each SNP status uses all reported CSs. `no_set` means zero reported sets. `outside` means no reported set contains the SNP.
  Neither implies zero PIP, absence from the tested SNPs or absence of an effect. High purity requires minimum |r| > 0.5.
  2ΔELL is twice the expected log likelihood difference from additive SuSiE, a descriptive regional score.
- `primary.csv` lists sets containing {PRIMARY}. β is from the NPMLE lead export. δ and lfsr are SNP-level except in cs_ columns.
  NPMLE and unimodal each lead at this SNP in 20 tissues, with negative δ in all 20. SNP lfsr < 0.05 in 13 and 14.
- `secondary.csv` lists each set containing {LEAD} or {PARTNER}, the two members of thyroid Slider L3.
  Adrenal overlap uses L2 from the same Slider prior or NPMLE for additive. Jaccard is intersection size divided by union size.
  The partner is the only SNP common to all five overlapping Slider sets under each prior. Only thyroid and adrenal share the lead.
  None of these five sets reaches CS δ lfsr < 0.10. SNP overlap alone does not identify a shared causal variant.
- Empty cells indicate unavailable or inapplicable evidence. n2 counts counted-allele homozygotes.
  Forced δ has no SNP estimate. Alpha is the SNP probability within that component. PIP is marginal across components.
  Component LBF is a conditional association log Bayes factor from the targeted three-tissue export.

## SHA-256 inputs

"""
    (out / "provenance.md").write_text(notes + "".join(f"- `{sha(p)}`  `{p.as_posix()}`\n" for p in files), encoding="utf8")
    print(f"{out}   {len(tissue_rows)} tissues, {len(primary)} primary and {len(secondary)} secondary sets")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "01")
