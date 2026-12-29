"""Rebuild the NPMLE case matrix. Supply a fresh result ID from susie_mix.

The original purity heatmap covers all comparable fits. The case table omits
only 0-to-0 pairs. Region indicators count each gene and tissue once.
Changed leads compare assigned high-purity pairs only. The "untied" columns
also require unique maxima under both models according to the MIX18 follow-up.
"""
import csv
import hashlib
import math
from collections import Counter, defaultdict
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory

SCAN = Path("slider_fit_npmle_unimod/summaries/npmle/vs_susie1.0")
SUMMARY = Path("summary/analysis")
REVIEW = SUMMARY / "gtex_cases_65958480_01/sets.csv"
TARGETS = SUMMARY / "gtex_case_extensions_65958480_02/targets.csv"
MEMBERS = Path("enrichment/comparison/mix18_followup/e1997c7d83caa2c6e82a0fcef191cbf6/"
               "20261225T224609_2437963/tables/cs/cs_membership.csv")
FLAGS = ["calls", "large", "screened", "newlead", "multiple", "job", "untied"]
SOURCES = {Path("script/analysis/case_studies/case_matrix.py")}


def read(path):
    SOURCES.add(path)
    with path.open(encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f)


def save(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def key(r):
    return r["gene"], r["tissue"]


def pages():
    priority = ["slider_cs_lfsr_lt_0.05", "slider_more_cs", "slider_lead_lfsr_lt_0.05"]
    found = {}
    for r in read(SCAN / "plot/slider_page_index.csv"):
        category = r["folder"].split("/")[0]
        if r["status"] != "ok" or category not in priority:
            continue
        path = SCAN / "plot" / r["pdf"]
        assert path.is_file() and int(r["page"]) > 0
        value = (priority.index(category), path.as_posix(), int(r["page"]))
        found[key(r)] = min(value, found.get(key(r), value))
    return {k: v[1:] for k, v in found.items()}


def changes(membership):
    # Do not use cross-products of leads or an unmatched lead in a 1-to-2 region.
    used_a, used_b = set(), set()
    all_gaps, unique_gaps = defaultdict(list), defaultdict(list)
    for r in read(SCAN / "agreement_matches.csv"):
        if min(float(r["additive_purity"]), float(r["slider_purity"])) <= .5:
            continue
        k = key(r)
        a, b = (k, r["additive_cs"]), (k, r["slider_cs"])
        assert a not in used_a and b not in used_b
        used_a.add(a)
        used_b.add(b)
        z = membership[b]
        assert r["matched"] == "TRUE" and int(r["n_intersection"]) > 0
        assert z["additive_cs"] == r["additive_cs"]
        distance = int(r["lead_distance_bp"])
        assert (distance > 0) == (r["same_lead"] == "FALSE")
        if z["lead_group"] != "tied_lead":
            assert (distance > 0) == (z["changed_lead"] == "TRUE")
            if distance:
                unique_gaps[k].append(distance)
        if distance:
            all_gaps[k].append(distance)
    assert used_b == {q for q, r in membership.items() if r["additive_cs"] != "NA"}
    assert len(used_b) == 23265
    assert sum(map(len, all_gaps.values())) == 1525
    assert sum(map(len, unique_gaps.values())) == 875
    return all_gaps, unique_gaps


def screen(membership):
    calls, large, screened = Counter(), set(), set()
    seen = set()
    for r in read(REVIEW):
        if r["method"] != "npmle" or not r["additive"] or float(r["cs_lfsr"]) >= .05:
            continue
        k = key(r)
        q = (k, r["cs"])
        z = membership[q]
        assert q not in seen and float(r["purity"]) > .5
        seen.add(q)
        assert math.isclose(float(z["cs_lfsr"]), float(r["cs_lfsr"]), abs_tol=1e-10)
        assert r["lead_snp"].startswith(z["lead_snp"] + "_")
        assert z["lead_tied"] == r["lead_tied"] and z["n_dup"] == r["n_dup"]
        calls[k] += 1
        if abs(float(r["lead_delta_mean"])) <= .42:
            continue
        large.add(k)
        if (float(r["lead_pip"]) >= .5 and float(r["zero_fraction"]) == 0
                and min(int(r["lead_n" + i]) for i in "012") >= 10
                and r["n_dup"] == "0" and r["lead_tied"] == "FALSE"):
            screened.add(k)
    assert seen == {q for q, r in membership.items() if float(r["cs_lfsr"]) < .05}
    assert len(seen) == 1307 and len(screened) == 12
    return calls, large, screened


def build(out):
    membership = {(key(r), r["cs"]): r for r in read(MEMBERS) if r["method"] == "npmle"}
    assert len(membership) == 25875
    counts = Counter(k for k, cs in membership)
    gaps, unique = changes(membership)
    calls, large, screened = screen(membership)
    jobs = {key(r) for r in read(TARGETS)}
    assert len(jobs) == 419
    links = pages()
    matrix = {(a, b): dict(a=a, b=b, total=0, **dict.fromkeys(FLAGS, 0))
              for b in range(8) for a in range(6)}
    cases = {}
    covered = set()
    for r in read(SCAN / "agreement_likelihood_audit.csv"):
        k = key(r)
        assert k not in covered
        covered.add(k)
        assert r["purity_rule"] == ">" and float(r["purity_threshold"]) == .5
        assert r["n_additive"] == r["n_slider"] and r["n_common_snps"] == r["n_snps_additive"] == r["n_snps_slider"]
        a, b = int(r["n_cs_additive"]), int(r["n_cs_slider"])
        assert counts[k] == b
        cell = matrix[a, b]
        cell["total"] += 1
        cell["job"] += int(k in jobs)
        if a == b == 0:
            continue
        assert math.isfinite(float(r["likelihood_difference"]))
        pdf, page = links.get(k, ("", ""))
        flags = dict(calls=int(k in calls), large=int(k in large), screened=int(k in screened),
                     newlead=int(k in gaps), multiple=int(calls[k] >= 2),
                     job=int(k in jobs), untied=int(k in unique))
        for name in FLAGS:
            if name != "job":
                cell[name] += flags[name]
        cases[k] = dict(gene=k[0], tissue=k[1], a=a, b=b, n=int(r["n_additive"]),
                        D=r["likelihood_difference"], **flags, pdf=pdf, page=page,
                        changed_bp=max(gaps.get(k, []), default=""),
                        untied_bp=max(unique.get(k, []), default=""))
    assert len(covered) == 398256 and len(cases) == 23936
    assert jobs - covered == {("PWP2", "Thyroid")}
    assert set(counts) <= cases.keys()
    assert all(cases[k]["pdf"] for k in calls)
    heatmap = {(a, int(r["n_cs_slider"])): int(r[f"additive_{a}_cs"])
               for r in read(SCAN / "agreement_high_purity_cs_count_table.csv") for a in range(6)}
    assert {k: r["total"] for k, r in matrix.items()} == heatmap
    assert sum(a * n for (a, b), n in heatmap.items()) == 23895
    assert sum(b * n for (a, b), n in heatmap.items()) == 25875
    assert sum(n for (a, b), n in heatmap.items() if b > a) == 2279
    save(out / "matrix.csv", list(matrix.values()))
    save(out / "cases.csv", [cases[k] for k in sorted(cases)])
    save(out / "inputs.csv", [dict(path=p.as_posix(), sha256=sha(p)) for p in sorted(SOURCES)])
    print("Case regions", len(cases), "with source plots", sum(bool(r["pdf"]) for r in cases.values()))
    print("Matrix totals", {f: sum(r[f] for r in matrix.values()) for f in ["total", *FLAGS]})
    print("0,0", matrix[0, 0])


if __name__ == "__main__":
    label = sys.argv[1]
    if not __debug__ or not re.fullmatch("[a-z0-9_]+", label):
        raise ValueError("Use a fresh run ID and run with assertions enabled")
    dest = SUMMARY / label
    if dest.exists():
        raise FileExistsError(dest)
    with TemporaryDirectory(dir=SUMMARY) as tmp:
        stage = Path(tmp) / label
        stage.mkdir()
        build(stage)
        stage.rename(dest)
    print("Published", dest)
