"""Assemble the local case explorer from the validated R tables and source plots."""
import argparse
import csv
import json
from pathlib import Path
import re
import shutil
from html import escape
from pypdf import PdfReader


ROOT = Path(__file__).resolve().parents[3]
DEST = ROOT / "html_reports/cases"


def gallery(source, meta):
    """Use the same render as the PDF with the mean guides on a separate layer."""
    nav, panels = [], []
    w,h = meta['width'], meta['height']
    for i,page in enumerate(meta['pages'],1):
        if i in (1,6,11,19):
            name={1:"Five selected cases",6:"Other shared SNPs",11:"Other loci",19:"Paired PIPs"}[i]
            nav.append(f'<div class="tag">{name}</div>')
        preview=f"locus-{i:02d}.png"
        shutil.copyfile(source/preview, DEST/preview)
        nav.append(f'<button type="button" id="choose{i}" aria-controls="view{i}" '
                   f'aria-pressed="{str(i==1).lower()}"><span>{i:02d}</span>'
                   f'{escape(page["title"])}<small>{escape(page["kind"])}</small></button>')
        overlay=[]
        for x,y,u,v in page['lines']:
            overlay.append(f'<path d="M{x:.3f} {h-y:.3f}L{u:.3f} {h-v:.3f}" stroke="#9c3a52" '
                f'stroke-width="1.2" stroke-dasharray="4 3"/><circle cx="{(x+u)/2:.3f}" cy="{h-(y+v)/2:.3f}" '
                f'r="3" fill="white" stroke="#9c3a52" stroke-width="1.35"/>')
        hide=' hidden' if i>1 else ''
        panels.append(f'<div id="view{i}"{hide}><a class="art" href="visual_cases.pdf#page={i}" '
                      f'target="_blank" rel="noopener"><img src="{preview}" width="{w}" height="{h}" '
                      f'alt="{escape(page["title"]+" | "+page["label"])}">'
                      f'<svg class="guide" aria-hidden="true" viewBox="0 0 {w} {h}">{"".join(overlay)}</svg></a></div>')
    return ('<div class="choose" aria-label="Select a case">' + ''.join(nav) + '</div>'
            '<div class="canvas">' + ''.join(panels) + '</div>')


def profile_table(plots):
    """One row per illustrated shared SNP, paired across the two priors."""
    samples={}
    with (plots/'shared_snp_profiles.csv').open(encoding='utf-8',newline='') as f:
        for d in csv.DictReader(f):
            k=(int(d['review_page']),d['gene'],d['snp'])
            samples.setdefault(k,[]).append(d)
    assert len(samples)==7 and sum(map(len,samples.values()))==124
    rows=[]
    for (page,gene,snp),records in sorted(samples.items()):
        n,u=[{r["tissue"] for r in records if float(r[f])<.05} for f in ("lfsr","unimodal_lfsr")]
        assert n and u and len(records)==len({r['tissue'] for r in records})
        sign={float(r[delta])>0 for r in records for delta,called in
              [('delta_mean',n),('unimodal_delta_mean',u)] if r['tissue'] in called}
        assert len(sign)==1
        diff=', '.join(sorted(n^u)) or '—'
        rows.append(f'<tr><td><a href="visual_cases.pdf#page={page}">{escape(gene)}</a></td>'
                    f'<td>{"Positive" if True in sign else "Negative"}</td><td>{len(records)}</td>'
                    f'<td>{len(n)}</td><td>{len(u)}</td><td>{len(n&u)}</td><td>{escape(diff)}</td></tr>')
    return ''.join(rows)


def build(run,gaps,visual):
    if not all(re.fullmatch("[a-z0-9_]+",k) for k in (run,gaps,visual)):
        raise ValueError("Invalid run name")
    plots=ROOT/"plot/analysis"/visual
    meta=json.loads((plots/"pages.json").read_text(encoding="utf-8"))
    assert (meta["run"],meta["gaps"],meta["visual"])==(run,gaps,visual)
    assert len(meta["pages"])==len(PdfReader(plots/"visual_cases.pdf").pages)==19
    assert len(PdfReader(plots/"selected_cases.pdf").pages)==5
    assert [x["title"].split(' · ')[0] for x in meta['pages'][:5]]==['SLC37A3','ZNF205','TSKS','ERAP2','RGS11']
    assert [x["title"] for x in meta["pages"][10:13]]==["MDGA1 · Esophagus","MYLK4 · Lung","YBEY · Skin"]
    with (ROOT/"summary/analysis"/gaps/"lead_distances.csv").open(encoding="utf-8-sig",newline="") as f:
        refs={(d["method"],d["case_id"],d["cs"]):d for d in csv.DictReader(f)}
    assert len(refs)==4245
    base = ROOT / "summary/analysis" / run

    def read(name):
        with (base / (name + ".csv")).open(encoding="utf-8-sig", newline="") as handle:
            yield from csv.DictReader(handle)

    def val(x):
        if not x:
            return None
        if x in ("TRUE", "FALSE"):
            return x == "TRUE"
        if x.isdigit():
            return int(x)
        return float("%.7g" % float(x))

    def fields(row, names):
        return [val(row[n]) for n in names.split()]

    data = {}
    for method in ("npmle", "unimodal"):
        profile = ("slider_fit_npmle_unimod/summaries/" + method +
                   "/vs_susie1.0/plot/multi_tissue_slider/tissue_profiles.pdf")
        if not (ROOT / profile).is_file():
            raise FileNotFoundError(profile)
        cases = {}
        for r in read("sets"):
            if r["method"] != method:
                continue
            k = r["case_id"]
            if k not in cases:
                if not (ROOT / r["pdf"]).is_file():
                    raise FileNotFoundError(r["pdf"])
                cases[k] = dict(g=r["gene"], t=r["tissue"], n=int(r["donors"]),
                    prior=val(r["prior_pct"]), add=val(r["additive"]), slider=int(r["slider"]),
                    calls=int(r["cs_calls"]), zeros=val(r["zero_fraction"]),
                    gap=val(r["gap_bp"]), ref=r["add_snp"], refTie=val(r["additive_lead_tied"]),
                    pdf=r["pdf"]+"#page="+r["page"], sets=[])
            d=refs[method,k,r["cs"]]
            assert (d["gene"],d["tissue"],d["lead_snp"])==(r["gene"],r["tissue"],r["lead_snp"])
            if r["gap_bp"]:
                assert r["gap_bp"]==d["gap_bp"]
            ref={n:d[n] for n in ("add_cs","add_snp","low_cs","low_snp")}
            ref.update({n:val(d[n]) for n in ("matched","gap_bp","add_tied","add_pip","add_size",
                "slider_tss_bp","add_tss_bp","n_intersection","jaccard","additive_lead_in_slider",
                "slider_lead_in_additive","low_gap_bp","low_tied","low_purity","low_assigned")})
            cases[k]["sets"].append([r["cs"], r["lead_snp"], *fields(r,
                "lead_pip lead_n0 lead_n1 lead_n2 lead_delta_mean lead_lfsr cs_delta_mean cs_lfsr "
                "n_snps purity n_dup lead_tied lead_delta_forced"), r["paper_class"],ref])
        look = {(c["g"], c["t"]): c for c in cases.values()}
        assert len(look) == len(cases)
        for i, r in enumerate((r for r in read("multiple") if r["method"] == method), 1):
            c = cases[r["case_id"]]
            assert c["calls"] == 2 and c["g"] == r["gene"] and c["t"] == r["tissue"]
            c["book"] = i
        assert all((c["calls"] >= 2) == ("book" in c) for c in cases.values())

        pairs = {}
        for r in read("recurrent"):
            if r["method"] != method:
                continue
            key = (r["gene"], r["snp"])
            pairs[key] = dict(g=r["gene"], s=r["snp"], page=int(r["profile_page"]),
                sign="+" if int(r["positive"]) else "−", nt=int(r["nt"]),
                leads=int(r["n_lead"]), strong=int(r["n_high_pip_lead"]), tissues=[])
        for r in read("qualifying_tissues"):
            if r["method"] != method:
                continue
            p = pairs[r["gene"], r["snp"]]
            assert p["page"] == int(r["profile_page"])
            assert p["sign"] == ("+" if r["direction"] == "positive" else "−")
            pdf = ""
            if r["lead"] == "TRUE":
                c = look[r["gene"], r["tissue"]]
                assert any(s[1] == r["snp"] for s in c["sets"])
                pdf = c["pdf"]
            p["tissues"].append([r["tissue"], *fields(r,
                "donors prior_pct delta_mean lfsr pip n0 n1 n2 lead lead_tied n_dup"), pdf])
        for p in pairs.values():
            assert len(p["tissues"]) == p["nt"]
            assert sum(t[9] for t in p["tissues"]) == p["leads"]
        stats = [[r["support"], *fields(r, "cutoff eligible recurrent same mixed genes")]
                 for r in read("concordance") if r["method"] == method]
        assert len(pairs) == next(x[3] for x in stats if x[:2] == ["member", .05])
        data[method] = dict(cases=list(cases.values()), stats=stats, profile=profile,
            pairs=sorted(pairs.values(), key=lambda p: (-p["strong"], -p["leads"], -p["nt"], p["g"])))
        print(method, len(cases), "regions with a CS or lead call,", len(pairs), "recurrent pairs")

    # The prose and genotype panels describe this completed scan. Fail before
    # publication if rerunning with a different scan would invalidate the text.
    groups = {}
    for method, nm, ng, n_called, n_recur in (("npmle", 38, 24, 1612, 3935),
                                               ("unimodal", 29, 18, 1428, 3289)):
        d = data[method]
        assert sum(c["calls"] for c in d["cases"]) == n_called
        assert all(sum(s[9] < .05 for s in c["sets"]) == c["calls"] for c in d["cases"])
        groups[method] = {(c["g"], c["t"]): c for c in d["cases"] if c["calls"] >= 2}
        assert len(groups[method]) == nm and len({g for g, t in groups[method]}) == ng
        assert all(c["calls"] == 2 for c in groups[method].values())
        assert len(d["pairs"]) == n_recur
    assert groups["unimodal"].keys() <= groups["npmle"].keys()
    assert sum(c["add"] is None for c in groups["npmle"].values()) == 8
    assert sum(len({s[8] > 0 for s in c["sets"] if s[9] < .05}) == 2
               for c in groups["npmle"].values()) == 25
    assert ["member", .05, 126900, 3935, 3935, 0, 211] in data["npmle"]["stats"]
    assert ["member", .1, 126900, 6535, 6477, 58, 365] in data["npmle"]["stats"]
    signs = {}
    for pair in data["npmle"]["pairs"]:
        signs.setdefault(pair["s"], set()).add(pair["sign"])
    assert len(signs) == 3577 and sum(len(x) > 1 for x in signs.values()) == 170
    preferred = {c["t"] for c in data["npmle"]["cases"] if c["prior"] < 5 and c["n"] >= 300}
    assert preferred == {"Colon", "Esophagus"}
    html = Path(__file__).with_suffix(".html").read_text(encoding="utf-8")
    assert html.count("__DATA__") == 1
    html = html.replace("__RUN__", run).replace("__DATA__",
        json.dumps(data, ensure_ascii=False, separators=(",", ":")).replace("<", r"\u003c"))
    DEST.mkdir(parents=True, exist_ok=True)
    large = [r for r in read("sets") if abs(float(r["cs_delta_mean"])) > .5
             and float(r["cs_lfsr"]) < .05]
    primary = [r for r in large if r["method"] == "npmle"]
    selected = [r for r in primary if int(r["donors"]) >= 300 and float(r["prior_pct"]) < 5]
    assert (len(primary), len(selected), sum(abs(float(r["cs_delta_mean"])) > .6
            for r in selected)) == (211, 8, 5)
    large.sort(key=lambda r: (r["method"], -abs(float(r["cs_delta_mean"]))))
    with (DEST / "large_delta.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(large[0]))
        writer.writeheader()
        writer.writerows(large)
    for count,n,matched,far in [(1,828,822,36),(2,67,64,3)]:
        group=[c for c in data['npmle']['cases'] if c['add']==1 and c['slider']==count and c["calls"]]
        pairs=[s[16] for c in group for s in c['sets'] if s[16]['matched']]
        assert (len(group),len(pairs),sum(r['gap_bp']>=10000 for r in pairs))==(n,matched,far)
    both=[c for c in data['npmle']['cases'] if c['add']==1 and c['slider']==2 and c['calls']==2]
    assert [(c['g'],c['t']) for c in both]==[('NBPF26','Blood')]
    assert all(s[12]>0 for s in both[0]['sets'])
    for gene,tissue,number in [('PWP2','Thyroid',12),('TOX2','Nerve',9),('NBPF26','Blood',35)]:
        c,=[c for c in data["npmle"]["cases"] if (c['g'],c['t'])==(gene,tissue)]
        assert c['book']==number
    for name in ("visual_cases.pdf","selected_cases.pdf"):
        shutil.copyfile(plots/name,DEST/name)
    html=(html.replace("__GALLERY__",gallery(plots,meta)).replace("__GAPS__",gaps)
              .replace("__PAGES__",str(len(meta['pages'])))
              .replace("__PROFILE_ROWS__",profile_table(plots))
              .replace("__VISUAL__",visual))
    assert "__GALLERY__" not in html and "__GAPS__" not in html
    (DEST / "index.html").write_text(html, encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", help="ID in summary/analysis")
    parser.add_argument("gaps")
    parser.add_argument("visual")
    build(**vars(parser.parse_args()))
