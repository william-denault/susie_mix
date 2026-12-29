"""Validate RCC jobs 66127123 and 66173564, retaining the original case tables.

Run at the project root with Python 3.11+ and a new summary name, e.g.
python -B script/analysis/case_studies/validate_lbf_plus.py validated_lbf_66173564_01

The merged files retain the first export's schemas. Native component and
lead log BFs quantify association conditional on other effects. Keep the
region-level expected log-likelihood difference separate from these values.
"""
from collections import Counter
import csv
import hashlib
import math
from pathlib import Path
import re
import statistics
import sys
from tempfile import TemporaryDirectory

from validate_native_lbf import (INPUTS, NATIVE, PREVIOUS, PRIORS, ROOT, SCAN,
                                 close, cs, index, pair, read, save)

BASE = ROOT / "validated_lbf_66127123_01"
EXTRA = ROOT / "case_lbf_66173564"
GAIN = ROOT / "gtex_gain_examples_65958480_01"
UNPAIRED = {("PWP2", "Thyroid"), ("KANK3", "Testis")}


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def load_export(folder, plan, n, model_counts):
    targets = index(read(plan / "targets.csv"), pair)
    assert len(targets) == n
    # If only the two data CSVs have been transferred, reconcile every row
    # against the original submitted targets, archived scan and RCC counts.
    if (folder / "targets.csv").exists():
        assert targets == index(read(folder / "targets.csv"), pair)
    marker = folder / "COMPLETE"
    if marker.exists():
        INPUTS.add(marker)
        assert marker.read_text().splitlines()[:2] == [
            f"targets {n}", f"sets {sum(model_counts.values())}"]
    regions = index(read(folder / "regions.csv"), lambda z: (pair(z), z["method"]))
    assert set(regions) == {(k, m) for k in targets for m in PRIORS}
    sets = index(read(folder / "sets.csv"), cs)
    assert Counter(k[2] for k in sets) == model_counts
    assert all(k[:2] in targets for k in sets)
    return targets, regions, sets


def verify_scan(targets, regions, sets, method):
    folder = SCAN / method / "vs_susie1.0"
    found = set()
    for r in read(folder / "agreement_summary.csv"):
        k = pair(r)
        if k not in targets:
            continue
        assert k not in found and r["slider_status"] == "ok", (k, method)
        found.add(k)
        z = regions[k, method]
        for col in z.keys() & r.keys():
            expected = "" if r[col] == "NA" else r[col]
            assert expected == z[col] or (col == "likelihood_difference" and
                                           close(expected, z[col])), (k, method, col)
        assert math.isfinite(float(z["slider_ell"]))
        if k in UNPAIRED:
            assert z["status"] == "fit_unavailable" and r["additive_status"] == "missing_tissue"
            assert not z["additive_ell"] and not z["likelihood_difference"]
        else:
            assert z["status"] == "comparable" and z["sample_check"] == "counts_match_ids_unavailable"
            assert z["n_slider"] == z["n_additive"]
            assert z["n_common_snps"] == z["n_snps_slider"] == z["n_snps_additive"]
            d = 2 * (float(z["slider_ell"]) - float(z["additive_ell"]))
            assert close(z["likelihood_difference"], d), (k, method)
    assert found == set(targets)

    seen = set()
    for r in read(folder / "agreement_cs.csv"):
        if pair(r) not in targets:
            continue
        assert r["model"] in ("slider", "additive")
        model = method if r["model"] == "slider" else "additive"
        k = (*pair(r), model, r["cs"])
        assert k not in seen, k
        seen.add(k)
        z = sets[k]
        assert all(z[f] == r[f] for f in ("lead_snp", "component", "n_snps")), k
        assert all(close(z[f], r[f]) for f in ("purity", "lead_pip")), k
        members = set(r["members"].split(";"))
        assert z["lead_snp"] in members and len(members) == int(z["n_snps"]), k
    assert seen == {k for k in sets if k[2] in ("additive", method)}
    counts = Counter(k[:3] for k in seen)
    for k in targets:
        z = regions[k, method]
        assert counts[(*k, method)] == int(z["n_cs_slider"])
        assert counts[(*k, "additive")] == int(z["n_cs_additive"] or 0)


def checked_evidence(row, regions, recon):
    k = cs(row)
    model = row["model"]
    ref = regions[pair(row), "npmle" if model == "additive" else model]
    tested = int(ref["n_snps_additive" if model == "additive" else "n_snps_slider"])
    assert row["lbf_status"] == "ok" and row["high_purity"] in ("TRUE", "FALSE"), k
    assert (float(row["purity"]) > .5) == (row["high_purity"] == "TRUE"), k
    alpha = float(row["lead_alpha"])
    lead = float(row["lead_lbf"])
    component = float(row["component_lbf"])
    assert 0 < alpha <= 1 and math.isfinite(lead) and math.isfinite(component), k
    # Older additive SuSiE includes sqrt(eps) in each term of the normalizer.
    offset = math.log1p(tested * math.sqrt(sys.float_info.epsilon)) if model == "additive" else 0
    assert close(component, lead - math.log(tested * alpha) + offset), k
    reconstructed = difference = ""
    if k in recon:
        original = recon[k]
        assert original["component"] == row["component"] and original["lead_snp"] == row["lead_snp"], k
        reconstructed = original["component_logbf_uniform"]
        if reconstructed:
            difference = component - float(reconstructed)
            assert close(difference, offset), k
    return dict(row, tested_snps=tested, reconstructed_uniform_lbf=reconstructed,
                saved_minus_reconstructed=difference, legacy_offset=offset,
                status=ref["status"], sample_check=ref["sample_check"])


def validate(out):
    csv.field_size_limit(16 * 1024 * 1024)
    INPUTS.add(Path("script/analysis/case_studies/validate_lbf_plus.py"))
    more, new_regions, new_sets = load_export(EXTRA, GAIN, 12, dict(additive=15, npmle=23, unimodal=23))
    old, regions, sets = load_export(NATIVE, PREVIOUS, 419, dict(additive=423, npmle=775, unimodal=753))
    assert old.keys().isdisjoint(more)
    targets = old | more
    regions.update(new_regions)
    sets.update(new_sets)
    assert len({k[:2] for k in sets}) == 416
    assert all(k[0] == "TSKS" for k in targets.keys() - {k[:2] for k in sets})
    for method in PRIORS:
        verify_scan(targets, regions, sets, method)
    assert all(regions[k, "npmle"]["additive_ell"] == regions[k, "unimodal"]["additive_ell"]
               for k in targets)
    recon = index((r for r in read(PREVIOUS / "components.csv") if pair(r) in targets), cs)
    assert recon.keys() <= sets.keys()
    evidence = [checked_evidence(r, regions, recon) for r in sets.values()]
    original = index(read(BASE / "evidence.csv"), cs)
    assert original.keys() == {k for k in sets if k[:2] in old}
    for row in evidence:
        if cs(row) in original:
            assert original[cs(row)] == {k: str(v) for k, v in row.items()}, cs(row)

    counts = []
    for model in ("additive", *PRIORS):
        rows = [r for r in evidence if r["model"] == model]
        dual = [r for r in rows if r["reconstructed_uniform_lbf"]]
        d = [float(r["likelihood_difference"]) for r in regions.values()
             if r["method"] == model and r["status"] == "comparable"]
        assert len(d) == (0 if model == "additive" else 429)
        counts.append(dict(model=model, sets=len(rows), high_purity=sum(r["high_purity"] == "TRUE" for r in rows),
                           dual_source=len(dual), max_abs_difference=max(abs(r["saved_minus_reconstructed"]) for r in dual),
                           max_abs_corrected_difference=max(abs(r["saved_minus_reconstructed"] - r["legacy_offset"]) for r in dual),
                           paired_regions=len(d) if d else "", positive_D=sum(x > 0 for x in d) if d else "",
                           median_D=statistics.median(d) if d else ""))
    save(out / "evidence.csv", evidence)
    save(out / "sets.csv", list(sets.values()))
    save(out / "regions.csv", list(regions.values()))
    save(out / "targets.csv", list(targets.values()))
    save(out / "counts.csv", counts)
    save(out / "inputs.csv", [dict(path=p.as_posix(), sha256=digest(p)) for p in sorted(INPUTS)])
    (out / "COMPLETE").write_text(f"targets {len(targets)}\nsets {len(sets)}\nRCC jobs 66127123 and 66173564\n")


if __name__ == "__main__":
    label, = sys.argv[1:]
    if not __debug__ or not re.fullmatch("[a-z0-9_]+", label):
        raise ValueError("Use Python without -O and a fresh run ID.")
    output = ROOT / label
    if output.exists():
        raise FileExistsError(output)
    with TemporaryDirectory(dir=ROOT) as temp:
        stage = Path(temp) / label
        stage.mkdir()
        validate(stage)
        stage.rename(output)
    print("Verified 431 targets, 2,012 case components and 429 paired comparisons per prior in", output)
