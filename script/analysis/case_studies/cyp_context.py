"""CYP4F11 controls and exact cross-tissue overlap in the archived GTEx fits.

Run python -B script/analysis/case_studies/cyp_context.py NEW_NUMERIC_SUFFIX.
This script compares distinct fits. It does not run constrained models.
"""
import csv
import hashlib
import itertools
import math
import sys
from pathlib import Path


BASE = Path("summary/analysis")
SRC = BASE / "cyp_manu_65958480_01"
TISSUE = BASE / "cyp4f11_concordance_65958480_01/tissues.csv"
P = "chr19_15934939_G_A_b38_G"
S = "chr19_15917047_A_T_b38_A"
B = "chr19_15941423_C_T_b38_C"
PRIORS = ("npmle", "unimodal")
MODELS = ("additive",) + PRIORS
AD = "Adrenal Gland"
TH = "Thyroid"
FIVE = [TH, AD, "Skin", "Lung", "Nerve"]


def load(path, gene=False):
    with path.open(encoding="utf-8-sig", newline="") as f:
        lines = itertools.chain([next(f)], (s for s in f if "CYP4F11" in s)) if gene else f
        return [r for r in csv.DictReader(lines) if not gene or r["gene"] == "CYP4F11"]


def save(path, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def digest(f):
    d = hashlib.sha256()
    with f.open("rb") as fp:
        for block in iter(lambda: fp.read(1 << 20), b""):
            d.update(block)
    return d.hexdigest()


def members(r):
    return set(r["members"].split(";")) if r else set()


def role(sets, tag):
    match = [r for r in sets if tag in members(r)]
    assert len(match) <= 1
    if not match:
        return "outside" if sets else "no_set"
    r = match[0]
    val = "lead" if r["lead_snp"] == tag else "member"
    return val if float(r["purity"]) > .5 else val + "_low"


def secondary(sets):
    match = [r for r in sets if members(r) & {S, B}]
    assert len(match) <= 1
    return match[0] if match else {}


def snps(v):
    return ";".join(sorted(v))


def position(snp):
    return int(snp.split("_")[1]) if snp else ""


def mass(weights, vs):
    assert vs <= weights.keys()
    return math.fsum(weights[j] for j in vs)


def compare(source, other, reference):
    """Reference weights always refer to the adrenal component from the same prior."""
    a, b, weights = members(source), members(other), reference
    common = a & b
    va = a & weights.keys()
    vb = b & weights.keys()
    return dict(add_cs=other.get("cs"), add_lead=other.get("lead_snp"), add_size=other.get("n_snps"),
                add_purity=other.get("purity"), add_component_lbf=other.get("component_lbf"),
                add_lead_pip=other.get("lead_pip"), common=len(common) if other and source else None,
                common_members=snps(common), slider_only_members=snps(a-b), additive_only_members=snps(b-a),
                same_lead=source["lead_snp"] == other["lead_snp"] if other and source else None,
                adrenal_size=len(weights), adrenal_coverage=math.fsum(weights.values()),
                slider_adrenal_common=len(va) if source else None,
                slider_adrenal_alpha=mass(weights, va) if source else None,
                add_adrenal_common=len(vb) if other else None,
                add_adrenal_alpha=mass(weights, vb) if other else None)


def main(suffix):
    if not (__debug__ and suffix.isdigit()):
        raise ValueError("Provide a fresh numeric suffix with assertions enabled")
    out = BASE / f"cyp_context_65958480_{suffix}"
    if out.exists():
        raise FileExistsError(out)
    refs = {r["file"]: r["sha256"] for r in load(SRC / "manifest.csv")}
    paths = [TISSUE, SRC / "sets.csv", SRC / "tag_profile.csv"]
    counts, sets, tags = map(load, paths)
    tissues = sorted({r["tissue"] for r in counts})
    assert len(tissues) == len(counts) == 27
    by_t = {r["tissue"]: r for r in counts}
    by_tag = {(r["tissue"], r["model"], r["snp"]): r for r in tags}
    assert len(by_tag) == len(tags) == 27 * 4 * 4
    local = {}
    for t in tissues:
        for m in MODELS:
            rows = [r for r in sets if (r["tissue"], r["model"]) == (t, m)]
            local[t,m] = rows
            assert len(rows) == int(by_t[t][m+"_sets"])
            assert sum(float(r["purity"]) > .5 for r in rows) == int(by_t[t][m+"_high_purity"])
            assert all(r["lead_snp"] in members(r) and len(members(r)) == int(r["n_snps"]) for r in rows)
            for tag in (P, S, B):
                row = by_tag[t,m,tag]
                assert role(rows,tag).removesuffix("_low") == row["status"]
                assert by_t[t]["donors"] == row["donors"] and by_t[t]["common_snps"] == row["common_snps"]
                if row["n0"]:
                    assert sum(int(float(row["n"+k])) for k in ("0","1","2")) == int(row["donors"])
    adrenal = {}
    for prior, n in zip(PRIORS, (25, 27)):
        a = secondary(local[AD,prior])
        path = (Path("slider_fit_npmle_unimod/summaries") / prior /
                "vs_susie1.0/plot/multi_tissue_slider/high_purity_members.csv")
        paths.append(path)
        rows = [r for r in load(path,True) if r["tissue"] == AD and r["cs"] == a["cs"] and r["method"] == prior]
        weights = {r["snp"]:float(r["alpha"]) for r in rows}
        assert len(weights) == len(rows) == n and weights.keys() == members(a)
        assert math.isclose(math.fsum(weights.values()),float(a["cs_coverage"]))
        adrenal[prior] = weights
    for path in paths:
        assert digest(path) == refs[path.as_posix()], path
    summaries, pairs, focal = [], [], []
    for t in FIVE + [x for x in tissues if x not in FIVE]:
        row = by_t[t]
        add = local[t,"additive"]
        baseline = secondary(add)
        summary = dict(tissue=t, n=row["donors"], snps=row["common_snps"], additive_all=row["additive_sets"],
                       additive_retained=row["additive_high_purity"], additive_P=role(add,P),
                       additive_S=role(add,S), additive_B=role(add,B),
                       additive_secondary_lead_bp=position(baseline.get("lead_snp")))
        for m in PRIORS:
            v = local[t,m]
            weights = adrenal[m]
            r = secondary(v)
            p = by_tag[t,m,P]
            s = by_tag[t,m,S]
            b = by_tag[t,m,B]
            vals = dict(retained=row[m+"_high_purity"], P=role(v,P), P_n2=int(float(p["n2"])) if p["n2"] else None,
                        P_delta=p["delta"], P_lfsr=p["lfsr"], P_pip=p["pip"], S=role(v,S), B=role(v,B),
                        secondary_lead_bp=position(r.get("lead_snp")))
            summary.update({m+"_"+k:x for k,x in vals.items()})
            for source, other in itertools.product(v or [{}], add or [{}]):
                pairs.append(dict(tissue=t, prior=m, slider_cs=source.get("cs"), slider_size=source.get("n_snps"),
                                  slider_lead=source.get("lead_snp"), slider_lead_pip=source.get("lead_pip"),
                                  slider_component_lbf=source.get("component_lbf"), slider_purity=source.get("purity"),
                                  **compare(source,other,weights)))
            all_local = set().union(*(members(o) for o in add))
            if r:
                assert t in FIVE and P not in members(r)
                relevant = [j for j in (s,b) if j["snp"] in members(r)]
                assert all(j["alpha"] and j["cs"] == r["cs"] for j in relevant)
                # Nerve has B only. No alpha is imputed for its unreported S tag.
                x = compare(r,baseline,weights)
                focal.append(dict(tissue=t, prior=m, n=row["donors"], primary_delta=p["delta"],
                                  primary_lfsr=p["lfsr"], slider_cs=r["cs"], slider_size=r["n_snps"],
                                  lead_bp=position(r["lead_snp"]), lead_pip=r["lead_pip"], purity=r["purity"],
                                  component_lbf=r["component_lbf"], cs_lfsr=r["cs_lfsr"],
                                  forced_fraction=r["cs_forced_mass"], coverage=r["cs_coverage"],
                                  S=role(v,S), B=role(v,B), S_pip=s["pip"], B_pip=b["pip"],
                                  S_add_pip=by_tag[t,"additive",S]["pip"], B_add_pip=by_tag[t,"additive",B]["pip"],
                                  S_status=s["delta_status"], B_status=b["delta_status"],
                                  S_n2=s["n2"], B_n2=b["n2"], n_tags=len(relevant),
                                  reported_tag_alpha=math.fsum(float(j["alpha"]) for j in relevant),
                                  n_shared_any_local_additive=len(members(r) & all_local),
                                  **{k:v for k,v in x.items() if not k.endswith("_members")}))
            assert all(bool(members(u) & weights.keys()) == bool(members(u) & {S,B}) for u in v+add)
        summaries.append(summary)
    assert len(summaries) == 27 and len(focal) == 10
    assert [sum(int(r[k+"_retained"]) for r in summaries) for k in MODELS] == [26,33,33]
    assert all(r["npmle_"+k]==r["unimodal_"+k] for r in summaries for k in ("P","S","B","retained","secondary_lead_bp"))
    for m, expected in zip(PRIORS,(13,14)):
        selected = [r for r in summaries if r[m+"_P"]=="lead"]
        assert len(selected)==20 and sum(float(r[m+"_P_lfsr"]) < .05 for r in selected)==expected
        assert all(float(r[m+"_P_delta"]) < 0 for r in selected)
        assert {r["tissue"] for r in selected if r[m+"_S"]=="lead"}=={AD,TH}
        assert {r["tissue"] for r in selected if r[m+"_B"]=="member"}==set(FIVE)
        comp = {r["tissue"]:r for r in focal if r["prior"]==m}
        assert [comp[t]["n_shared_any_local_additive"] for t in FIVE] == [0,0,31,28,5]
        assert comp["Skin"]["add_adrenal_common"]==comp["Skin"]["slider_adrenal_common"]==len(adrenal[m])
        assert all(comp[t]["same_lead"] for t in ("Skin","Lung")) and not comp["Nerve"]["same_lead"]
        assert comp["Nerve"]["n_tags"]==1 and members(secondary(local[TH,m]))=={S,B}
        assert all(float(comp[t]["primary_lfsr"])<.05 and float(comp[t]["cs_lfsr"])>.10 for t in FIVE)
    out.mkdir()
    save(out/"tissues.csv",summaries)
    save(out/"components.csv",pairs)
    save(out/"secondary.csv",focal)
    (out/"review.md").write_text(review(summaries,focal),encoding="utf-8")
    paths.extend([Path(__file__).resolve().relative_to(Path.cwd()),SRC/"manifest.csv",*sorted(out.iterdir())])
    save(out/"manifest.csv",[dict(file=f.as_posix(),sha256=digest(f)) for f in paths])
    print(out, len(summaries),"regions,",len(pairs),"component comparisons including placeholders,",len(focal),"secondary sets")


def review(summaries, focal):
    def n(x): return f"{float(x):.3f}" if x else "–"
    def bp(x): return f"{int(x):,}" if x else "–"
    detail=[]
    for r in [v for v in focal if v["prior"]=="npmle"]:
        detail.append(f'| {r["tissue"]} | {r["n"]} | {n(r["primary_delta"])} | {bp(r["lead_bp"])} | '
                      f'{r["n_shared_any_local_additive"]}/{r["slider_size"]} | {n(r["S_pip"])} | '
                      f'{n(r["B_pip"])} | {n(r["reported_tag_alpha"])} |')
    table=[]
    for r in summaries:
        table.append(f'| {r["tissue"]} | {r["n"]} | {r["additive_all"]} / {r["additive_retained"]} | '
                     f'{r["npmle_retained"]} | {r["additive_P"]} | {r["npmle_P"]} | '
                     f'{n(r["npmle_P_delta"])} | {r["npmle_S"]} | {r["npmle_B"]} |')
    return """# CYP4F11 across the 27 GTEx tissue groups

The archive supplies summaries of full Slider and additive SuSiE fits. Forcing one SNP to be additive inside Slider is a separate analysis. These comparisons identify useful controls for that refit. Neither the component labels nor a change in the number of retained sets establishes why another signal appears.

**P** is the recurrent primary SNP rs12985091 (chr19:15,934,939). **S** is the additional thyroid and adrenal lead rs60938236 (15,917,047). **B** is its thyroid CS partner rs56028435 (15,941,423). All coordinates use GRCh38.

## Which tissues are informative?

Five tissues have a retained Slider CS containing S or B. In each, both priors give a SNP lfsr below 0.05 for P and a CS lfsr above 0.10 for this other set. Both priors agree on its lead. The table uses NPMLE. Overlap counts members of that Slider set in **any** reported SuSiE CS in the same tissue. Tag mass sums the component probabilities of S and B **inside the set**. Only B contributes in nerve.

| Tissue | Donors | P δ | Other lead (bp) | Overlap | S PIP | B PIP | Tag mass |
|---|---:|---:|---:|---:|---:|---:|---:|
"""+"\n".join(detail)+"""

- **Thyroid and adrenal gland** have no additive CS containing any member of their extra Slider set. Their primary SNP is a singleton under both Slider priors. Constraining just P in each of these fits is equivalent to constraining its original CS. The adrenal S and B were already constrained because each has four two-copy donors. Check whether a nearby SNP replaces P before interpreting the loss or survival of S.
- **Skin** provides the closest comparison by membership. Every member of the adrenal set (25 under NPMLE, 27 under the unimodal prior) appears in both the 36-SNP skin SuSiE set and the 31-SNP skin Slider set. Skin keeps the same local lead, chr19:15,936,948. Its S and B carry only 0.127 of the local component probability together.
- **Lung** also keeps its original local lead, chr19:15,956,102. Its 35-SNP SuSiE set contains 22/25 and 24/27 members of the adrenal sets. The overlapping variants carry 0.804 and 0.803 of the respective **adrenal** component probabilities. These directional overlaps measure coverage of adrenal candidates. They cannot determine shared causation.
- **Nerve** retains the partner B but moves the lead from B to chr19:15,934,484. Seven of the eight nerve SuSiE candidates appear in adrenal L2, yet these seven account for only 0.089 of the adrenal NPMLE component probability. Tracking only S or only the number of sets would miss the change.
- **Other groups** have no reported set in either model containing any member of the adrenal secondary CS. Breast, esophagus and small intestine cross the purity filter at P. Vaginal tissue has a Slider primary set despite no reported SuSiE set. Testis gains a different second group of SNPs. In adipose tissue and colon, P shows sign support under both priors but remains the sole retained signal.

Thyroid also has another association. Slider L1 contains all ten original additive L1 candidates among 23 SNPs, with a changed lead. The component association log Bayes factors are 74.48 in additive SuSiE and 7.29 in Slider NPMLE, while the additional Slider L3 has 51.24. They condition on different fitted effects. Follow the original L1 and both focal variants in the refits to check for redistribution of support. Do not interpret a difference of component log Bayes factors as a test for non-additivity.

## All 27 groups

Additive counts show all reported sets then retained sets. Both Slider priors give the same retained counts and P, S and B membership roles. Only retained Slider sets are available. The changes from 26 retained additive sets to 33 retained sets per Slider prior include seven groups with a gain of one set each.

| Tissue | n | Additive all / retained | Slider retained | Additive P | Slider P | NPMLE P δ | Slider S | Slider B |
|---|---:|---:|---:|---|---|---:|---|---|
"""+"\n".join(table)+"""

A suffix `_low` marks a reported set with purity at most 0.5. `outside` means the SNP is outside all reported sets in a fit that has at least one set. `no_set` means the fit reports no set. Neither implies zero PIP. Blank estimates are unavailable or inapplicable. Donor counts match across fits, but donor identity and cross-tissue overlap cannot be checked here.

## Tables and provenance

- [tissues.csv](tissues.csv) provides the primary result, counts and target roles for each tissue and model. [secondary.csv](secondary.csv) covers the ten secondary sets across both priors, including forced status, tag support, local overlaps and conditional component log Bayes factors where available. [components.csv](components.csv) compares each Slider CS with every local additive CS, retaining empty placeholders. Primary and secondary roles use exact variants, independent of component number.
- The columns ending in `adrenal_alpha` sum the adrenal component weights on the intersection between a set and the adrenal CS from the indicated prior. They use the entire component as denominator and leave weights outside the adrenal CS uncounted. For instance, skin covers all of adrenal L2, accounting for 0.951 of its NPMLE component probability. These are descriptive overlaps from selected tissues. They do not establish replication.
- Run `python -B script/analysis/case_studies/cyp_context.py 02` from the project root with a fresh numeric suffix. Python 3.9 or newer and the standard library suffice. [Manifest](manifest.csv) identifies the script, inputs and products. The earlier [CYP4F11 analysis](../cyp_manu_65958480_01/provenance.md) documents the archived scan.
"""


if __name__ == "__main__":
    main(*sys.argv[1:])
