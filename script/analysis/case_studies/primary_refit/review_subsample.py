"""Verify RCC 66197944 and summarize the paired CYP4F11 thyroid subsamples.

From the susie_mix root run python -B script/analysis/case_studies/primary_refit/review_subsample.py 01
Use a fresh numeric destination suffix for each audit. No fit objects or donor IDs are used.
"""
import csv
import hashlib
import itertools
import sys
import zipfile
from pathlib import Path


BASE = Path("summary/analysis")
SOURCE = BASE / "primary_refit_subsample_66197944"
MAIN = BASE / "primary_refit_main_66197922/inputs.csv"
SCRIPT = Path(__file__).resolve().relative_to(Path.cwd())
BUNDLE = Path("primary_refit.zip")
MODELS = ("additive", "npmle")
SIZES = (115, 141)
REPS = range(1, 21)
TAGS = {"primary": "chr19_15934939_G_A_b38_G", "secondary": "chr19_15917047_A_T_b38_A",
        "partner": "chr19_15941423_C_T_b38_C", "other": "chr19_15923904_A_G_b38_A"}


def read(f):
    with f.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def write(f, rows):
    with f.open("x", encoding="utf8", newline="") as stream:
        w = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def check_archive():
    with zipfile.ZipFile(SOURCE / "review.zip") as z:
        assert z.testzip() is None
        files = [SOURCE.parent / name for name in z.namelist()]
        assert {p.name for p in files} == {"COMPLETE", "provenance.txt", "inputs.csv",
                                           "subsample_draws.csv", "subsample_summary.csv"}
        assert all(p.parent == SOURCE and p.read_bytes() == z.read(SOURCE.name+"/"+p.name) for p in files)
    assert (SOURCE/"COMPLETE").read_text().strip() == "subsample 66197944"
    observed = {r["source"]:r["md5"] for r in read(SOURCE/"inputs.csv")}
    reference = {r["source"]:r["md5"] for r in read(MAIN)}
    assert len(observed) == 8 and observed.items() <= reference.items()
    with zipfile.ZipFile(BUNDLE) as z:
        data = z.read("primary_refit/SHA256SUMS")
        assert hashlib.md5(data).hexdigest() == observed["release"]
        for line in data.decode("ascii").splitlines():
            h, name = line.split()
            assert hashlib.sha256(z.read(name)).hexdigest() == h
        for name in ("run.R", "subsample.R"):
            local = SCRIPT.parent / name
            assert local.read_text(encoding="utf-8-sig").encode("utf8") == z.read("primary_refit/"+name)
            files.append(local)
    return files + [SCRIPT, SOURCE/"review.zip", BUNDLE, MAIN]


def validate():
    draws = read(SOURCE/"subsample_draws.csv")
    key = {}
    for r in draws:
        assert (r["gene"], r["tissue"], r["status"], r["n_full"]) == ("CYP4F11", "Thyroid", "ok", "390")
        assert r["snp"] == TAGS[r["tag"]]
        for col in ("n", "replicate", "n0", "n1", "n2", "n_hp", "seed", "n_snps"):
            r[col] = int(r[col])
        for col in ("tag_retained","any_cs","high","lead_high","low_only","forced",
                    "primary_and_tag","primary_and_shared"):
            r[col] = {"TRUE":True, "FALSE":False, "":None, "NA":None}[r[col]]
        n, i, m, tag = r["n"],r["replicate"],r["model"],r["tag"]
        assert r["seed"] == 4210000+i and r["tag_retained"] and r["n0"]+r["n1"]+r["n2"] == n
        assert 0 <= float(r["pip"]) <= 1 and 3632 <= r["n_snps"] <= 3634
        assert not r["lead_high"] or r["high"]
        assert not r["high"] or r["any_cs"]
        assert r["low_only"] == (r["any_cs"] and not r["high"])
        if m == "npmle":
            assert r["forced"] == (min(r["n0"],r["n1"],r["n2"]) < 5)
        key[n,i,m,tag] = r
    assert len(key) == len(draws) == 320
    assert set(key) == set(itertools.product(SIZES,REPS,MODELS,TAGS))
    for n,i,tag in itertools.product(SIZES,REPS,TAGS):
        a,b = [key[n,i,m,tag] for m in MODELS]
        for field in ("n0","n1","n2","n_snps"):
            assert a[field] == b[field] and key[115,i,"additive",tag][field] <= key[141,i,"additive",tag][field]
    summary = read(SOURCE/"subsample_summary.csv")
    assert len(summary) == len({(r["n"],r["tag"]) for r in summary}) == 8
    for r in summary:
        n,tag = int(r["n"]),r["tag"]
        assert int(r["failed_qc"]) == 0 and int(r["planned"]) == int(r["retained"]) == int(r["paired"]) == 20
        pairs=[]
        for m in MODELS:
            rows = [key[n,i,m,tag] for i in REPS]
            for field,col in (("low_only","low_only"),("high","high"),("lead_high","lead")):
                assert sum(q[field] for q in rows) == int(r[m+"_"+col])
            if m=="npmle":
                assert sum(q["forced"] for q in rows)==int(r["forced"])
            pairs.append({q["replicate"] for q in rows if q["primary_and_shared"]})
        a,b=pairs
        for outcome,count in (("both",len(a&b)),("neither",20-len(a|b)),
                              ("additive_only",len(a-b)),("npmle_only",len(b-a))):
            assert int(r["shared_pair_"+outcome]) == count
    return key


def one_fit(key,n,i,m):
    rows = [key[n,i,m,tag] for tag in TAGS]
    p,s,b,o = rows
    for field in ("primary_and_shared","n_hp","n_snps"):
        assert len({r[field] for r in rows}) == 1
    joint = p["primary_and_shared"]
    # This equivalence is specific to the observed draws. The broader endpoint permits B alone.
    assert joint == s["primary_and_tag"] == (p["lead_high"] and s["lead_high"])
    if joint:
        assert p["n_hp"] == 2 and p["high"] and s["high"] and not o["high"]
    return dict(n=n,replicate=i,model=m,cs=p["n_hp"],p_high=p["high"],s_high=s["high"],b_high=b["high"],
                s_or_b_high=s["high"] or b["high"],p_lead=p["lead_high"],s_lead=s["lead_high"],
                distinct_P_S=joint,distinct_P_B=b["primary_and_tag"],forced_S=s["forced"],
                two_copy_S=s["n2"],marker_count=p["n_snps"])


def aggregate(records, model, size):
    rows=[r for r in records if r["model"]==model and (r["n"]==size or size=="pooled")]
    counts = [r["cs"] for r in rows]
    assert max(counts)==2
    metrics = ("p_high","s_high","b_high","s_or_b_high","p_lead","s_lead","distinct_P_S","distinct_P_B")
    forced = [r for r in rows if r["forced_S"]]
    return dict(n=size,model=model,draws=len(rows),sum_high_cs=sum(counts),
                no_cs=counts.count(0),one_cs=counts.count(1),two_cs=counts.count(2),
                **{k:sum(r[k] for r in rows) for k in metrics},
                two_cs_without_pair=sum(r["cs"]==2 and not r["distinct_P_S"] for r in rows),
                S_forced=len(forced) if model=="npmle" else None,
                S_forced_with_distinct_P_S=sum(r["distinct_P_S"] for r in forced) if model=="npmle" else None)


def paired(rows, size):
    by_draw = {(r["n"], r["replicate"], r["model"]): r for r in rows}
    which = SIZES if size == "pooled" else (size,)
    pairs = [[by_draw[n, i, m] for m in MODELS] for n, i in itertools.product(which, REPS)]
    diffs = [b["cs"] - a["cs"] for a, b in pairs]
    assert len(diffs) == 20 * len(which) and set(diffs) <= {0, 1, 2}
    assert all(not a["distinct_P_S"] for a, b in pairs)
    return dict(equal_cs=diffs.count(0), plus_one_cs=diffs.count(1), plus_two_cs=diffs.count(2),
                fewer_cs=sum(x < 0 for x in diffs),
                slider_only_pair=sum(b["distinct_P_S"] for a, b in pairs))


def review(records, key, suffix):
    checks = []
    lines = []
    for n, m in itertools.product((*SIZES, "pooled"), MODELS):
        r = aggregate(records, m, n)
        cmp = paired(records, n)
        r.update(cmp if m == "npmle" else dict.fromkeys(cmp))
        checks.append(r)
        label = "Slider NPMLE" if m == "npmle" else "SuSiE 1.0"
        lines.append(f'| {n} | {label} | {r["draws"]} | {r["sum_high_cs"]} | {r["two_cs"]} | '
                     f'{r["p_high"]} | {r["s_or_b_high"]} | {r["distinct_P_S"]} |')
    # Check every number used in the interpretation against this archive.
    wins = {n: {r["replicate"] for r in records if r["n"] == n and r["distinct_P_S"]} for n in SIZES}
    assert wins == {115: {14, 20}, 141: {14, 16, 20}}
    for n, reps in wins.items():
        for i in reps:
            assert float(key[n,i,"npmle","primary"]["tag_lfsr_high"]) < .001
    for n, i in itertools.product(SIZES, REPS):
        s = key[n,i,"npmle","secondary"]
        assert s["forced"] == (s["n2"] < 5)
    a, b = checks[-2:]
    assert (a["two_cs"], b["two_cs"], b["two_cs_without_pair"]) == (3, 27, 22)
    assert (b["equal_cs"], b["plus_one_cs"], b["plus_two_cs"], b["fewer_cs"]) == (16, 23, 1, 0)
    assert [(r["S_forced"], r["S_forced_with_distinct_P_S"]) for r in checks[1::2]] == [(10,2),(5,1),(15,3)]
    assert (min(r["marker_count"] for r in records), max(r["marker_count"] for r in records)) == (3632,3634)
    table = "\n".join(lines)
    note = f"""# CYP4F11 in smaller thyroid samples

Slider recovered the two focal leads in separate credible sets (CSs) in **2/20** thyroid samples of 115 donors and **3/20** of 141 donors. Matched additive SuSiE recovered the pair in **0/20** at each size. Of the 27 Slider fits with two high-purity CSs, **22 lacked the focal pair**. Counting any two CSs would overstate how often the same variants were recovered.

| Thyroid n | Model | Fits | Total CSs | Fits with two CSs | P in a CS | S or B in a CS | Separate P and S |
|---|---|---:|---:|---:|---:|---:|---:|
{table}

Only 95% CSs with purity > 0.5 count. P is chr19 15,934,939, S is 15,917,047 and B is the other thyroid secondary CS member at 15,941,423 (GRCh38). The job required a CS with P but neither S nor B, and a separate CS containing S or B without P. Here that broader outcome agreed exactly with separate P and S sets, and P and S led those sets. A single CS spanning the sites did not count. A proxy replacing a focal variant could escape this definition.

## Pairing and interpretation

Each of 20 permutations of 390 thyroid donors contributed nested samples of 115 and 141. Different permutations can reuse donors. The five recoveries came from just three permutations, 14 and 20 at both sizes and 16 only at 141. The pooled denominator of 40 matched comparisons is descriptive. Across these comparisons Slider had one extra CS in 23, two extra in one and the same count in 16.

Only sample sizes mimic small intestine and adrenal gland. Both models used the same thyroid donors and SNPs within each draw. Both rank transformations, sex adjustment and tissue SNP filtering were repeated. Slider used the full thyroid NPMLE prior and a cold start. This comparison cannot isolate the effect of allowing nonadditivity at P because it lacks a Slider refit fixing P alone.

The conditional SNP-level local false sign rate for P was below 0.001 in all five recoveries. With fewer than five two-copy donors at S, Slider fixed its departure from additivity to zero in 10/20 smaller draws and 5/20 larger ones, including two of two and one of three recoveries, respectively. Those constraints supply no evidence for an additive shape at S.

## Audit and provenance

Job 66197944 supplied 320 tag records across 80 fits. All four tags survived in every draw, including the additional marker at 15,923,904. The candidate count ranged from 3,632 to 3,634. The audit checked the paired grid, genotype counts, seed schedule, all eight summary rows, the exported archive, the staged R release and eight matching input fingerprints from job 66197922. It used exported counts and flags and did not reconstruct CS membership or donor identities. Nesting follows the released sampling code.

In `checks.csv`, high and lead columns count fits. The final five columns compare matched Slider and SuSiE fits and appear once per size on the Slider row. `manifest.csv` records SHA-256 digests. From the project root, reproduce with Python {sys.version.split()[0]} and a fresh numeric suffix in place of {suffix}.

```sh
python -B {SCRIPT.as_posix()} {suffix}
```
"""
    return checks, note


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    if len(sys.argv) != 2 or not sys.argv[1].isascii() or not sys.argv[1].isdigit():
        raise SystemExit("Specify a fresh numeric suffix, e.g. 01")
    suffix = sys.argv[1]
    dest = BASE / f"primary_subsample_review_66197944_{suffix}"
    if dest.exists():
        raise SystemExit(f"Refusing to replace {dest}")
    files = check_archive()
    key = validate()
    records = [one_fit(key, n, i, m) for n, i, m in itertools.product(SIZES, REPS, MODELS)]
    checks, note = review(records, key, suffix)
    dest.mkdir()
    write(dest / "checks.csv", checks)
    (dest / "review.md").write_text(note, encoding="utf8", newline="\n")
    files.extend([dest / "checks.csv", dest / "review.md"])
    write(dest / "manifest.csv", [dict(path=p.as_posix(), sha256=hashlib.sha256(p.read_bytes()).hexdigest())
                                  for p in sorted(files)])
    print(f"Verified {len(key)} tag rows, {len(records)} fits and 40 matched comparisons. Wrote {dest}")


if __name__ == "__main__":
    main()
