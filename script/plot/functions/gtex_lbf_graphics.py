"""Conditional association evidence for individual and cross-tissue GTEx panels."""
from gtex_case_graphics import INK, TEAL, BLUE, PALE, SUB, GRID, rect, text, line

BAND = 156


def compare_lbf(z, saved):
    """Compare assigned pairs only. A separate label marks exact low-purity leads."""
    def fetch(model, label, lead):
        r = saved[z["gene"], z["tissue"], model, label]
        if r["lead_snp"] != lead or r["lbf_status"] != "ok":
            raise ValueError(f"Archived lead or log BF mismatch for {z['gene']} {label}")
        return r

    if (z["gene"], z["tissue"]) == ("CBS", "Lung") and not any(k[:2] == ("CBS", "Lung") for k in saved):
        return None, None
    new = fetch("npmle", z["cs"], z["lead_snp"])
    if z.get("lead_pip") and abs(float(new['lead_pip']) - float(z['lead_pip'])) > 1e-7:
        raise ValueError(f"Lead PIP mismatch for {z['gene']}")
    old = None
    if z["matched"] == "TRUE":
        old = fetch("additive", z["add_cs"], z["add_snp"])
        assert float(old["purity"]) > .5
    elif z["low_snp"] == z["lead_snp"]:
        old = fetch("additive", z["low_cs"], z["low_snp"])
        assert float(old["purity"]) <= .5
    return new, old


def evidence_band(cv, rows, saved, switches=False):
    """The association BF tests a component. Its value is not evidence against additivity."""
    assert 1 <= len(rows) <= 5
    line(cv, 30, BAND, 834, BAND, GRID)
    text(cv, 30, 134, "Conditional association evidence", 13, INK, True)
    text(cv, 510, 134, "Slider  /  NPMLE", 11, TEAL, True, "right")
    text(cv, 822, 134, "SuSiE 1.0", 11, BLUE, True, "right")
    text(cv, 38, 113, "Gene and tissue" if switches else "Tissue", 10, SUB, True)
    xs = (258, 408, 510, 570, 720, 822)
    for x, label in zip(xs, ["Set", "Component LBF", "Lead LBF"] * 2):
        text(cv, x, 113, label, 10, SUB, True, "right")
    low = False
    for j, z in enumerate(rows):
        y = 92 - j * 17
        if j % 2 == 0:
            rect(cv, 30, y-4, 804, 17, PALE)
        name = z["gene"] + "  /  " + z["tissue"] if switches else z["tissue"]
        if switches and (z["gene"],z["tissue"]) == ("CBS","Lung"):
            name += "  (no export)"
        text(cv, 38, y, name, 10.5, INK, True, limit=190)
        for m, rec in enumerate(compare_lbf(z, saved)):
            triplet = ["—"] * 3
            if rec:
                label = rec["cs"]
                if float(rec["purity"]) <= .5:
                    label += "*"
                    low = True
                triplet = [label] + [f"{float(rec[f]):.2f}" for f in ("component_lbf", "lead_lbf")]
            for x, val in zip(xs[m*3:], triplet):
                text(cv, x, y, val, 10.5, [TEAL, BLUE][m], True, "right")
    if low:
        text(cv, 30, 24, "* The same lead occurs in a low-purity SuSiE set. Other comparisons use matched high-purity sets.", 10, SUB)
    elif len(rows) < 5:
        text(cv, 30, 24, "Each model uses its own lead SNP. A dash indicates no matched SuSiE set for this signal.", 10, SUB)
    text(cv, 30, 8, "Natural log BFs measure association conditional on other fitted effects. Use the δ lfsr to assess departures from additivity.", 10, SUB, limit=804)
