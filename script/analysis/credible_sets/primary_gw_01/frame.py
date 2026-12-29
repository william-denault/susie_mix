"""Reconstruct the GTEx v8 primary-coding frame from frozen paired summaries.

From the susie_mix root: python -B script/analysis/credible_sets/primary_gw_01/frame.py 01
Choose an unused numeric suffix. Only aggregate summary files are used.
"""
from collections import Counter, defaultdict
import csv
from hashlib import sha256
from pathlib import Path
import sys

ROOT = Path("slider_fit_npmle_unimod/summaries")
HP = "high_purity_counts_by_gene_tissue"
TOL = 1e-12
FILES = set()


def digest(path):
    h = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024**2), b""):
            h.update(block)
    return h.hexdigest()


def records(label, prior="npmle"):
    path = ROOT / prior / "vs_susie1.0" / ("agreement_" + label + ".csv")
    FILES.add(path)
    with path.open(newline="", encoding="utf-8-sig") as stream:
        yield from csv.DictReader(stream)


def write(path, data):
    with path.open("x", encoding="utf-8", newline="") as stream:
        table = csv.DictWriter(stream, fieldnames=list(data[0]), lineterminator="\n")
        table.writeheader()
        table.writerows(data)


def key(r):
    return r["gene"], r["tissue"]


def paired_counts(prior):
    counts = {}
    for r in records(HP, prior):
        k = key(r)
        assert k not in counts and r["purity_rule"] == ">" and float(r["purity_threshold"]) == .5
        for model in ("additive", "slider"):
            assert int(r["n_missing_purity_"+model]) == 0
            assert int(r["reported_n_cs_"+model]) == int(r["n_cs_"+model]) + int(r["n_at_or_below_threshold_"+model])
        counts[k] = tuple(int(r[f]) for f in ("n_cs_additive", "n_cs_slider", "reported_n_cs_additive", "reported_n_cs_slider"))
    return counts


def grade(a, s):
    # Outcome-independent main denominator. The extra a=0 arm is exploratory.
    return a >= 1 or s >= 2


def paired_frame():
    counts = paired_counts("npmle")
    other = paired_counts("unimodal")
    assert counts.keys() == other.keys() and len(counts) == 398256
    assert all((a, ar) == (other[k][0], other[k][2]) for k, (a, s, ar, sr) in counts.items())
    seen = set()
    strata = defaultdict(Counter)
    hist = defaultdict(Counter)
    rows = {}
    for r in records("counts_by_gene_tissue"):
        k = key(r)
        group = (r["tissue"], "All tissues")
        if r["status"] != "comparable":
            assert k not in counts and r["status"] in ("fit_unavailable", "sample_mismatch")
            # The raw agreement audit also emits two non-tissue records per
            # whole-gene error. They are not gene-by-tissue opportunities.
            if r["tissue"] in ("error", "gene"):
                assert r["status"] == "fit_unavailable"
                strata["All tissues"]["non_tissue_" + r["tissue"]] += 1
                continue
            for t in group:
                strata[t][r["status"]] += 1
            continue
        assert k in counts and k not in seen
        seen.add(k)
        assert r["additive_status"] == r["slider_status"] == "ok"
        assert r["sample_check"] == "counts_match_ids_unavailable"
        assert r["n_additive"] == r["n_slider"] and r["n_snps_additive"] == r["n_snps_slider"] == r["n_common_snps"]
        a, s, ar, sr = counts[k]
        u = other[k][1]
        assert (ar, sr) == (int(r["n_cs_additive"]), int(r["n_cs_slider"]))
        for t in group:
            hist["retained", t][a, s] += 1
            hist["reported", t][ar, sr] += 1
            strata[t].update(dict(comparable=1, a_sets=a, s_sets=s, u_sets=u, a_raw_sets=ar, s_raw_sets=sr,
                both_zero=a == s == 0, a0_s1=a == 0 and s == 1, a0_s2plus=a == 0 and s >= 2,
                a1=a == 1, a1_s0=a == 1 and s == 0, a1_s1=a == s == 1, a1_s2=a == 1 and s == 2,
                a1_s2plus=a == 1 and s >= 2, a1_u2plus=a == 1 and u >= 2, a1_both_priors_multi=a == 1 and min(s,u) >= 2,
                a2plus=a >= 2, a_positive=a > 0, s_multi=s >= 2, a_positive_s_multi=a > 0 and s >= 2,
                a_positive_gain=a > 0 and s > a, a_positive_loss=a > 0 and s < a, a_positive_equal=a > 0 and s == a,
                s_more=s > a, same_count=s == a, s_fewer=s < a, frame=grade(a,s),
                a1_s_cap=a == 1 and r["slider_converged"] == "FALSE",
                a1_s2plus_cap=a == 1 and s >= 2 and r["slider_converged"] == "FALSE"))
        if grade(a,s):
            rows[k] = dict(gene=k[0], tissue=k[1], n=int(r["n_additive"]), p=int(r["n_common_snps"]),
                           a_n=a, s_n=s, a_raw=ar, s_raw=sr, a_converged=r["additive_converged"],
                           s_converged=r["slider_converged"], u_n=u)
    assert seen == counts.keys() and len(strata) == 28
    for r in records("high_purity_cs_count_summary"):
        z = strata[r["tissue"]]
        for orig, field in (("n_gene_tissues","comparable"), ("n_cs_additive","a_sets"), ("n_cs_slider","s_sets"),
                            ("n_slider_more","s_more"), ("n_slider_fewer","s_fewer"), ("n_equal","same_count"),
                            ("reported_n_cs_additive","a_raw_sets"), ("reported_n_cs_slider","s_raw_sets")):
            assert z[field] == int(r[orig]), (field, r["tissue"])
    return rows, strata, hist


def attach_leads(rows, strata):
    groups = defaultdict(list)
    for r in records("cs"):
        k = key(r)
        # This file also contains unpaired fits. They must never enter the frame.
        if k not in rows:
            continue
        arm = {"additive":"a","slider":"s"}[r["model"]]
        assert r["converged"] == rows[k][arm+"_converged"]
        assert 1 <= int(r["lead_index"]) <= rows[k]["p"] and 0 <= float(r["lead_pip"]) <= 1 + 1e-10
        assert int(r["n_snps"]) == 1 + r["members"].count(";")
        groups[k, arm].append(r)
    for k, out in rows.items():
        retained = {}
        for arm in ("a","s"):
            sets = groups[k, arm]
            assert len(sets) == out[arm+"_raw"] == len({r["cs"] for r in sets})
            # Existing CS leads are within-component alpha maximizers. Only the
            # ranking *between sets* uses each such lead's marginal PIP.
            keep = sorted((r for r in sets if float(r["purity"]) > .5),
                          key=lambda r: (-float(r["lead_pip"]), int(r["lead_index"]), r["cs"]))
            assert len(keep) == out[arm+"_n"] == len({r["lead_snp"] for r in keep})
            retained[arm] = keep
            out[arm+"_lead"] = keep[0]["lead_snp"] if keep else ""
            out[arm+"_pip"] = keep[0]["lead_pip"] if keep else ""
            out[arm+"_size"] = keep[0]["n_snps"] if keep else ""
            tied = len(keep) > 1 and float(keep[0]["lead_pip"]) - float(keep[1]["lead_pip"]) <= TOL
            out[arm+"_tie"] = str(tied).upper()
            out[arm+"_leads"] = ";".join(r["lead_snp"] for r in keep)
        out["primary"] = out["a_lead"] or out["s_lead"]
        out["primary_source"] = "additive" if out["a_n"] else "npmle"
        out["screen"] = str(out["s_n"] >= 2).upper()
        assert out["primary"] and out["a_converged"] in ("TRUE","FALSE") and out["s_converged"] in ("TRUE","FALSE")
        if out["a_n"] == 1 and out["s_n"] >= 2:
            # These diagnostics count observed overlaps only, before any refit.
            a = set(retained["a"][0]["members"].split(";"))
            all_add = set().union(*(r["members"].split(";") for r in groups[k,"a"]))
            s = [set(r["members"].split(";")) for r in retained["s"]]
            n_ov = sum(bool(a & group) for group in s)
            anchor = sum(out["primary"] in group for group in s)
            for t in (k[1], "All tissues"):
                strata[t].update(dict(a1_s2_any_overlap=len(s)==2 and n_ov>0,
                    a1_s2_one_overlap=len(s)==2 and n_ov==1, a1_s2plus_one_overlap=n_ov==1,
                    a1_s2plus_anchor_in_one=anchor==1,
                    a1_s2plus_anchor_and_disjoint=anchor==1 and n_ov < len(s),
                    a1_s2plus_anchor_and_raw_disjoint=anchor==1 and any(not group & all_add for group in s),
                    a1_s2plus_singleton_primary=len(a)==1))


def validate(rows, strata):
    z = strata["All tissues"]
    assert len(rows) == z["frame"] == 22268
    assert z["a_positive"] == z["a1"] + z["a2plus"] == 22126
    assert z["a1"] == z["a1_s0"] + z["a1_s1"] + z["a1_s2plus"] == 20477
    assert z["a1_s2plus"] == 350 and z["a1_s2"] == 311
    assert z["s_multi"] == 2062 and z["a0_s2plus"] == 142
    assert z["a_sets"] == 23895 and z["s_sets"] == 25875 and z["u_sets"] == 25865
    assert z["both_zero"] + z["a0_s1"] + z["frame"] == z["comparable"]
    assert sum(z["a_positive_"+v] for v in ("gain","equal","loss")) == z["a_positive"]
    for gene,tissue,a,s,add,slider,secondary in [
        ("TSKS","Skin",1,2,49762292,49762292,49761973),
        ("CYP4F11","Thyroid",2,3,15935840,15934939,15917047),
        ("CYP4F11","Adrenal Gland",1,2,15934939,15934939,15917047)]:
        r = rows[gene,tissue]
        assert (r["a_n"],r["s_n"]) == (a,s)
        assert r["primary"].startswith("chr19_%d_" % add)
        assert r["s_lead"].startswith("chr19_%d_" % slider)
        assert "chr19_%d_" % secondary in r["s_leads"]


def run(suffix):
    out = Path("summary/analysis") / ("primary_gw_frame_" + suffix)
    if out.exists():
        raise FileExistsError("Choose a fresh numeric suffix: "+str(out))
    csv.field_size_limit(20_000_000)
    rows, strata, hist = paired_frame()
    attach_leads(rows, strata)
    validate(rows, strata)
    tissues = ["All tissues"] + sorted(set(strata)-{"All tissues"})
    fields = sorted(set().union(*strata.values()))
    totals = [dict(tissue=t, **{f:strata[t][f] for f in fields}) for t in tissues]
    cells = []
    for mode in ("retained","reported"):
        pairs = hist[mode, "All tissues"]
        for t in tissues:
            for a in range(1+max(x for x,y in pairs)):
                for s in range(1+max(y for x,y in pairs)):
                    cells.append(dict(count_type=mode,tissue=t,a_n=a,s_n=s,regions=hist[mode,t][a,s]))
    out.mkdir(parents=True)
    write(out/"frame.csv",[rows[k] for k in sorted(rows)])
    write(out/"counts.csv",totals)
    write(out/"cross_tab.csv",cells)
    write(out/"source_sha256.csv",[dict(file=p.as_posix(),sha256=digest(p)) for p in sorted(FILES|{Path(__file__).resolve().relative_to(Path.cwd())})])
    z = strata["All tissues"]
    (out/"README.md").write_text(f"""# Paired GTEx primary-coding sampling frame

Rebuild from the project root with Python 3 using an unused numeric suffix, for example `python -B script/analysis/credible_sets/primary_gw_01/frame.py 02`. No model is refitted here.

## Denominators

All {z['comparable']:,} comparable gene–tissue pairs have the same sample counts and SNP identities across the two original scans. The additive objects lack donor identifiers. We exclude {z['fit_unavailable']:,} tissue rows with unavailable fits and {z['sample_mismatch']:,} sample mismatches. The raw audit also includes {z['non_tissue_gene']:,} rows each with the labels gene and error in the tissue field. These are not tissues. The original CS file includes unpaired fits. The [counts](counts.csv) record all exclusions. The [cross-tabulations](cross_tab.csv) use only paired rows and include cells of size zero for each tissue. Reported sets use the native scan output. Retained sets additionally require minimum absolute correlation strictly above 0.50.

A and S denote the original retained counts under additive SuSiE and NPMLE Slider. The [frame](frame.csv) contains {len(rows):,} gene–tissue pairs across {len(set(g for g,t in rows)):,} genes. Every A ≥ 1 region is included irrespective of S, convergence or lfsr. The {z['a0_s2plus']:,} exploratory A = 0, S ≥ 2 regions have no additive primary and must stay out of additive-anchored rates. The other {z['both_zero']:,} regions with no retained set in either model and {z['a0_s1']:,} with A = 0, S = 1 remain in the census.

| Frozen comparison | Gene–tissue pairs |
|---|---:|
| A ≥ 1 | {z['a_positive']:,} |
| A ≥ 1 with more / equal / fewer S sets | {z['a_positive_gain']:,} / {z['a_positive_equal']:,} / {z['a_positive_loss']:,} |
| A = 1 | {z['a1']:,} |
| A = 1 with S = 0 / 1 / ≥ 2 | {z['a1_s0']:,} / {z['a1_s1']:,} / {z['a1_s2plus']:,} |
| A = 1 with S ≥ 2 under both priors | {z['a1_both_priors_multi']:,} |
| A = 1 with S ≥ 2 and NPMLE at iteration limit | {z['a1_s2plus_cap']:,} |
| A = 1 with S = 2 | {z['a1_s2']:,} |
| A = 1 with S = 2 and exactly one S set overlapping A | {z['a1_s2_one_overlap']:,} |
| A = 1 with S ≥ 2, additive lead in exactly one S set and another S set disjoint from all retained A | {z['a1_s2plus_anchor_and_disjoint']:,} |
| As above but disjoint from even low-purity reported A sets | {z['a1_s2plus_anchor_and_raw_disjoint']:,} |

These are screening counts only. Primary restriction experiments are required to attribute a difference to primary coding. A one-to-two count change can reflect a split, a proxy switch, a purity cutoff or a change in variance updates. Shared donors and nearby genes also prevent interpreting these rows as independent loci.

## Frame fields

The two keys are gene and tissue. n and p count samples and tested SNPs. The a and s prefixes identify additive SuSiE and NPMLE. The suffixes n and raw count retained and reported sets, respectively. u_n records the unimodal Slider retained count in the same pairs. The original convergence fields never condition inclusion. screen identifies S ≥ 2.

Within each retained set the frozen lead is the first maximum of the component alpha vector, as in sem_cs. We rank these leads by decreasing saved marginal PIP, breaking exact ties by increasing original column index then CS identifier. The leads fields list every retained lead in this order, separated by semicolons. The lead, pip and size fields refer to the first set. The tie flag identifies top two lead PIPs within 1e-12 across retained sets. Ties within a CS require the fit's component probabilities on Midway. The primary is the ranked additive lead for A ≥ 1, otherwise the NPMLE lead for the exploratory arm. In CYP4F11 thyroid these two anchors differ. The original thyroid case used the NPMLE anchor, whereas TSKS skin and CYP4F11 adrenal have concordant first leads.

The [source hashes](source_sha256.csv) bind the inputs to this script. This folder contains aggregate outputs only.
""",encoding="utf8")
    with (out/"SHA256SUMS").open("x",encoding="utf8",newline="\n") as stream:
        for p in sorted(out.iterdir()):
            if p.name != "SHA256SUMS":
                stream.write(f"{digest(p)}  {p.name}\n")
    print(out, len(rows), "regions", len(set(g for g,t in rows)), "genes")
    print(totals[0])


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 2 or not sys.argv[1].isascii() or not sys.argv[1].isdigit():
        raise SystemExit("Use Python with assertions enabled and pass an unused numeric suffix.")
    run(sys.argv[1])

