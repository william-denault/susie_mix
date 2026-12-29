"""Verify the targeted KANK3 refit without modifying either original scan."""
import csv
import io
from math import isclose
from pathlib import Path
from types import SimpleNamespace
from zipfile import ZipFile

PAIR = ("KANK3", "Testis")
SOURCE = Path("summary/analysis/kank3_additive_66191108/review.zip")
SOURCES = {SOURCE, Path("script/analysis/case_studies/kank3_review.py")}
MODELS = ("additive", "npmle", "unimodal")


def load(evidence, historical):
    """Require a matched run, saved Slider estimates and the same SNPs in every track."""
    with ZipFile(SOURCE) as z:
        def read(name):
            return z.read(SOURCE.parent.name + "/" + name).decode("utf-8-sig")

        def table(name):
            records = list(csv.DictReader(io.StringIO(read(name + ".csv"))))
            assert {(r["gene"], r["tissue"]) for r in records} == {PAIR}
            return records

        assert z.testzip() is None and read("COMPLETE").strip() == "Matched additive refit 66191108"
        regions, sets, comps, pips = map(table, ["regions", "sets", "components", "pips"])
    scores = {r["method"]: r for r in regions}
    assert len(regions) == 2 and set(scores) == set(MODELS[1:])
    assert len({r["additive_ell"] for r in regions}) == 1
    for r in regions:
        assert r["status"] == "matched_refit" and r["sample_check"] == "ids_match"
        assert r["n_additive"] == r["n_slider"] == "211"
        assert r["n_common_snps"] == r["n_snps_additive"] == r["n_snps_slider"] == "2491"
        assert r["n_cs_additive"] == "1" and r["n_cs_slider"] == "2"
        d = 2 * (float(r["slider_ell"]) - float(r["additive_ell"]))
        assert isclose(d, float(r["likelihood_difference"]), abs_tol=1e-8)
    assert [round(float(scores[m]["likelihood_difference"]), 2) for m in MODELS[1:]] == [25.98, 26.06]

    def index(records):
        return {(r["model"], r["cs"]): r for r in records}

    with evidence.open(encoding="utf-8-sig", newline="") as f:
        saved = index(r for r in csv.DictReader(f) if (r["gene"],r["tissue"]) == PAIR)
    with historical.open(encoding="utf-8-sig", newline="") as f:
        old = [r for r in csv.DictReader(f) if (r["gene"],r["tissue"]) == PAIR]
    by_cs = index(comps)
    assert len(sets) == len(comps) == len(by_cs) == 5
    assert set(saved) == {(m, c) for m in MODELS[1:] for c in ("L1", "L2")}
    assert set(by_cs) == set(index(sets)) == set(saved) | {("additive", "L1")}
    tracks = {m: {r["snp"]: r for r in pips if r["model"] == m} for m in MODELS}
    base = tracks["additive"]
    assert len(pips) == 3 * len(base) == 3 * 2491 and all(list(t) == list(base) for t in tracks.values())
    assert all(0 <= float(p["pip"]) <= 1 and p["snp"].split("_")[1] == p["position"] for p in pips)
    members = {}
    for k, r in by_cs.items():
        m, c = k
        assert all(r[f] == v for f, v in index(sets)[k].items())
        assert r["lbf_status"] == "ok" and r["high_purity"] == "TRUE" and float(r["purity"]) > .5
        assert sum(int(r["lead_n"+str(j)]) for j in range(3)) == 211
        if k in saved:
            assert r["lead_snp"] == saved[k]["lead_snp"]
            for f in ("component_lbf","lead_lbf","lead_pip","purity"):
                assert isclose(float(r[f]),float(saved[k][f]),abs_tol=1e-9)
        track = tracks[m]
        members[k] = set(r["members"].split(";"))
        assert members[k] == {p["snp"] for p in track.values() if p["cs"] == c}
        assert len(members[k]) == int(r["n_snps"]) and r["lead_snp"] in members[k]
        assert isclose(float(track[r["lead_snp"]]["pip"]),float(r["lead_pip"]),abs_tol=1e-10)
        assert isclose(max(float(track[s]["pip"]) for s in members[k]),float(r["lead_pip"]),abs_tol=1e-10)
    a = members["additive", "L1"]
    assert len(a) == 27 and len(old) == 4 and all(a == set(r["historical_additive_members"].split(";")) for r in old)
    first, second = (members["npmle", c] for c in ("L1", "L2"))
    assert len(first) == 25 and first < a and len(second) == 5 and second.isdisjoint(a)
    assert max(float(base[s]["pip"]) for s in second) < 6e-15
    assert by_cs["additive","L1"]["lead_position"] == "8331182"
    for m in MODELS[1:]:
        assert (members[m,"L1"], members[m,"L2"]) == (first,second)
        shared, extra = by_cs[m,"L1"], by_cs[m,"L2"]
        assert shared["lead_tied"] == "TRUE" and shared["lead_n2"] == "8"
        assert shared["lead_snp"] == by_cs["additive","L1"]["lead_snp"]
        assert extra["lead_position"] == "8309181" and extra["lead_n2"] == "32"
        assert extra["nearest_additive_lead_bp"] == "22001"
        assert round(float(extra["lead_pip"]),3) == .408
    assert [round(float(by_cs[m,c]["cs_lfsr"]),4) for m in MODELS[1:] for c in ("L1","L2")] == [
        .0434,.3210,.0758,.4136]
    return SimpleNamespace(scores=scores, components=comps, sets=sets, tracks=tracks,
                           second=sorted(second, key=lambda s:int(base[s]["position"])))
