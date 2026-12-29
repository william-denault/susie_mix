"""Audit every paired NPMLE region with a CS sign call. No re-fitting.

Run from the project root. Printed coordinates are used for display diagnostics
only. No individual points or extrapolated test statistics are written out.
"""
import csv
import hashlib
import platform
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean, median
from tempfile import TemporaryDirectory

import pypdf
from pypdf import PdfReader

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "plot/functions"))
from gtex_case_graphics import CIRCLES, DIAMONDS, TICKS, HORIZ, calibrate

BASE = Path("summary/analysis")
S = BASE / "gtex_cases_65958480_01"
L = BASE / "gtex_leads_65958480_01"
M = BASE / "gtex_case_matrix_65958480_01"
E = BASE / "validated_lbf_66173564_01"
ROOT = Path("slider_fit_npmle_unimod/summaries")
MASK = Path("enrichment/comparison/mix18_segdup/e1997c7d83caa2c6e82a0fcef191cbf6/tables/cs_mask.csv")
inputs = {Path(__file__).relative_to(Path.cwd()), Path("script/plot/functions/gtex_case_graphics.py")}


def rows(p):
    inputs.add(p)
    with p.open(encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f)


def save(p, data):
    with p.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(dict.fromkeys(k for r in data for k in r)))
        w.writeheader()
        w.writerows(data)


def manifest(paths):
    out = []
    for p in sorted(paths):
        with p.open("rb") as f:
            out.append(dict(path=p.as_posix(), sha256=hashlib.file_digest(f, "sha256").hexdigest()))
    return out


def key(r):
    return r["gene"], r["tissue"]


def density(d):
    xs = sorted(float(x) for a, y, x in CIRCLES.findall(d)
                if float(y) >= 530 and float(x)-float(a) <= 2)
    if len(set(xs)) < 2:
        return 0, 1
    return len(xs), max(b-a for a, b in zip(xs, xs[1:])) / (xs[-1]-xs[0])


def shape(groups, delta):
    """Compare plotted means, medians and leave-one-point-out means.

    Positive orientation means consistent with the sign of the fitted slider,
    allowing either direction of the homozygote contrast. No reconditioning.
    """
    def contrast(y):
        return y[1] - (y[0] + y[2])/2
    mu = list(map(mean, groups))
    med = list(map(median, groups))
    shift = contrast(mu)
    direction = 1 if (mu[2]-mu[0])*delta > 0 else -1
    out = dict(display_mean_gap=round(shift, 4), display_median_gap=round(contrast(med), 4),
               display_end_change=round(mu[2]-mu[0], 4),
               display_mean_agrees=direction * shift > 0,
               display_median_agrees=direction * contrast(med) > 0 and (med[2]-med[0])*(mu[2]-mu[0]) > 0)
    if min(map(len, groups)) > 1:
        # Each deletion changes only one mean. Extrema suffice for both contrasts.
        alt = []
        changes = []
        for i, g in enumerate(groups):
            for drop in (min(g), max(g)):
                m = mu.copy()
                m[i] += (mu[i]-drop)/(len(g)-1)
                alt.append(direction*contrast(m))
                changes.append((m[2]-m[0])*(mu[2]-mu[0]))
        out.update(display_min_oriented_gap=round(min(alt), 4),
                   display_drop_one_agrees=min(alt) > 0 and min(changes) > 0)
    return out


def display(page, sets):
    raw = page.get_contents().get_data()
    i, j = raw.index(b"(SuSiE Slider"), raw.index(b"Marginal PIPs")
    a, b = density(raw[:i]), density(raw[i:j])
    diag = dict(min_markers=min(a[0], b[0]), max_gap_fraction=max(a[1], b[1]))
    diag["dense"] = diag["min_markers"] > 1000 and diag["max_gap_fraction"] < .053
    d = raw[j:]
    panels = sorted((d.index(r["lead_snp"][3:].encode()), r["cs"], r) for r in sets)
    assert len(set(p[0] for p in panels)) == len(sets)
    for k, (start, cs, r) in enumerate(panels):
        part = d[start:panels[k+1][0] if k+1 < len(panels) else None]
        points = [(float(x), float(y)) for _, y, x in CIRCLES.findall(part)]
        count = [int(r["lead_n"+str(g)]) for g in range(3)]
        result = {**diag, "stack":max(Counter(y for x,y in points).values(), default=0)}
        if not min(count):
            yield cs, dict(result, display_status="empty genotype")
            continue
        ticks = list(map(float, TICKS.findall(part)))
        grid = [float(y) for l,y,h in HORIZ.findall(part) if float(h)-float(l)>125 and 80<float(y)<400]
        if len(ticks) != len(grid) or len(grid)<2 or len(DIAMONDS.findall(part))!=3:
            yield cs, dict(result, display_status="layout unavailable")
            continue
        val = calibrate(list(zip(grid, ticks)))
        groups = []
        for x, y in DIAMONDS.findall(part):
            group = [val(v) for u,v in points if abs(float(x)-u)<18]
            if not group or abs(mean(group)-val(float(y))) >= .001:
                break
            groups.append(group)
        if list(map(len, groups)) != count:
            yield cs, dict(result, display_status="marks unavailable")
            continue
        yield cs, dict(result, display_status="ok", **shape(groups, float(r["lead_delta_mean"] or 0)))


def collect():
    sets = defaultdict(list)
    by_pdf = defaultdict(list)
    links = {(*key(r),r["cs"]):r for r in rows(L/"lead_distances.csv") if r["method"]=="npmle"}
    all_n = [r for r in rows(S/"sets.csv") if r["method"]=="npmle" and int(r["cs_calls"])]
    assert sum(float(r["cs_lfsr"]) < .05 for r in all_n) == 1612
    for r in all_n:
        if not r["additive"]:
            continue
        d = links[(*key(r),r["cs"])]
        assert d["lead_snp"]==r["lead_snp"] and d["case_id"]==r["case_id"]
        sets[key(r)].append({**r,**d})
    assert len(sets)==1277
    for pair, rr in sets.items():
        r=rr[0]
        assert len(rr)==int(r["slider"]) and len({(z["pdf"],z["page"]) for z in rr})==1
        by_pdf[Path(r["pdf"])].append((int(r["page"]), pair))
    for path, subset in sorted(by_pdf.items()):
        inputs.add(path)
        with path.open("rb") as f:
            doc=PdfReader(f)
            for num, pair in sorted(subset):
                rr=sets[pair]
                found=dict(display(doc.pages[num-1], rr))
                for r in rr:
                    r.update(found[r["cs"]])
        print(path.name, len(subset), flush=True)
    return sets


def numerics(sets):
    priors = {r["tissue"]:r for r in rows(Path("output/figure_manuscript/priors/prior_ranked.csv"))}
    alt = {}
    for r in rows(ROOT/"unimodal/vs_susie1.0/plot/slider_case_credible_sets.csv"):
        if key(r) in sets and float(r["purity"])>.5:
            k=(*key(r),r["lead_snp"])
            assert k not in alt
            alt[k]=r
    masks = {(*key(r),r["model"],r["cs"]):r for r in rows(MASK) if key(r) in sets}
    matrix = {key(r):r for r in rows(M/"cases.csv") if key(r) in sets}
    saved = {(*key(r),r["model"],r["cs"]):r for r in rows(E/"sets.csv") if key(r) in sets}
    out=[]
    for pair, group in sorted(sets.items()):
        for r in group:
            prior=priors[r["tissue"]]
            assert abs(float(prior["npmle_pct"])-float(r["prior_pct"]))<1e-7
            assert sum(int(r["lead_n"+str(i)]) for i in range(3))==int(r["donors"])
            assert (int(r["additive"]),int(r["slider"]))==tuple(int(matrix[pair][s]) for s in ("a","b"))
            z=alt.get((*pair,r["lead_snp"]),{})
            for x in ("cs","lead_pip","cs_delta_mean","cs_lfsr","lead_delta_mean","lead_lfsr","n_snps","purity"):
                r["u_"+x]=z.get(x,"")
            r["u_prior_pct"]=prior["unimodal_pct"]
            r["D"]=matrix[pair]["D"]
            u_mask=masks.get((*pair,"unimodal",r["u_cs"]),{})
            if u_mask:
                assert u_mask["lead"]==r["lead_snp"]
            r["u_tied"]=u_mask.get("lead_tied","")
            for field in ("component_lbf","lead_lbf"):
                ev=saved.get((*pair,"npmle",r["cs"]),{})
                if ev:
                    assert ev["lead_snp"]==r["lead_snp"]
                r[field]=ev.get(field,"")
            r["min_group"]=min(int(r[f"lead_n{i}"]) for i in range(3))
            r["called"]=float(r["cs_lfsr"])<.05
            r["large"]=r["called"] and abs(float(r["lead_delta_mean"] or 0))>.42
            r["strict"]=r["large"] and r["min_group"]>=10 and float(r["lead_pip"])>=.5 and r["lead_tied"]=="FALSE" and r["n_dup"]=="0" and float(r["zero_fraction"])==0
            r["prior_agrees"]=bool(z) and r["called"] and float(z["cs_lfsr"])<.05 and float(z["lead_delta_mean"])*float(r["lead_delta_mean"])>0
            r["display_pass"]=r["display_status"]=="ok" and r["dense"] and r["stack"]<=4
            r["low_prior_large_n"]=float(r["prior_pct"])<5 and int(r["donors"])>=300
            out.append(r)
    return out


def run(tag):
    assert re.fullmatch(r"[a-z0-9_]+",tag)
    dest=BASE/tag
    if dest.exists():
        raise FileExistsError(dest)
    data=numerics(collect())
    calls=[r for r in data if r["called"]]
    assert len(calls)==1307
    counts=[]
    for label, select in [
        ("called",lambda r:True), ("large",lambda r:r["large"]),
        ("strict",lambda r:r["strict"]),
        ("strict + prior",lambda r:r["strict"] and r["prior_agrees"]),
        ("strict + prior + display",lambda r:r["strict"] and r["prior_agrees"] and r["display_pass"]),
        ("strict + low prior and large n",lambda r:r["strict"] and r["low_prior_large_n"]),
        ("low prior and large n",lambda r:r["low_prior_large_n"]),
        ("low prior and large n + large",lambda r:r["low_prior_large_n"] and r["large"]),
        ("additional from >=1 CS",lambda r:0<int(r["additive"])<int(r["slider"])),
        ("gain from >=1, large, unique, clean focal CS, n2>=10, zeros<5%",lambda r:
         0<int(r["additive"])<int(r["slider"]) and r["large"] and r["lead_tied"]=="FALSE" and r["n_dup"]=="0"
         and int(r["lead_n2"])>=10 and float(r["zero_fraction"])<.05)]:
        sub=[r for r in calls if select(r)]
        counts.append(dict(screen=label,sets=len(sub),regions=len(set(map(key,sub))),genes=len({r["gene"] for r in sub})))
    assert [z["regions"] for z in counts[:3]]==[1277,223,12]
    print(counts, Counter(r["display_status"] for r in calls))
    with TemporaryDirectory(dir=BASE) as temp:
        stage=Path(temp)/tag
        stage.mkdir()
        save(stage/"audit.csv", data)
        save(stage/"counts.csv", counts)
        save(stage/"inputs.csv",manifest(inputs))
        (stage/"versions.txt").write_text(f"Python {platform.python_version()}\npypdf {pypdf.__version__}\n", encoding="utf-8")
        stage.rename(dest)


if __name__=="__main__":
    run(sys.argv[1])
