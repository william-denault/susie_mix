"""Audit the 419-pair RCC export against archived GTEx CSs and reconstruction.

Run from susie_mix with a new summary identifier, e.g.
python -B script/analysis/case_studies/validate_native_lbf.py validated_lbf_66127123_01

Component and lead log BFs describe conditional association. A large log BF
does not establish a departure from additivity. D is a region-level score and
is summarized once per comparable gene, tissue and prior, including zero-CS
fits. The targets were selected for case review and are not a random sample.
"""
import csv
import hashlib
import math
import re
import statistics
import sys
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path("summary/analysis")
NATIVE = ROOT / "case_lbf_66127123"
PREVIOUS = ROOT / "gtex_case_extensions_65958480_02"
SCAN = Path("slider_fit_npmle_unimod/summaries")
PRIORS = ("npmle", "unimodal")
INPUTS = {Path("script/analysis/case_studies/validate_native_lbf.py"),
          Path("script/analysis/case_studies/lbf/export.R"), NATIVE / "COMPLETE"}
MISSING = ("PWP2", "Thyroid")


def read(path):
    INPUTS.add(path)
    with path.open(encoding="utf-8-sig", newline="") as handle:
        yield from csv.DictReader(handle)


def save(path, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def pair(row):
    return row["gene"], row["tissue"]


def cs(row):
    return (*pair(row), row["model"], row["cs"])


def close(x, y):
    return math.isclose(float(x), float(y), rel_tol=0, abs_tol=1e-7)


def index(rows, key):
    result = {}
    for row in rows:
        k = key(row)
        assert k not in result, k
        result[k] = row
    return result


def verify_scan(method, targets, regions, sets):
    folder = SCAN / method / "vs_susie1.0"
    seen = set()
    for row in read(folder / "agreement_summary.csv"):
        k = pair(row)
        if k not in targets:
            continue
        assert k not in seen
        seen.add(k)
        ref = regions[k, method]
        for col in ref.keys() & row.keys():
            observed = "" if row[col] == "NA" else row[col]
            assert observed == ref[col] or (col == "likelihood_difference" and
                                             close(observed, ref[col])), (k, method, col)
        if k == MISSING:
            assert ref["status"] == "fit_unavailable" and row["additive_status"] == "missing_tissue"
            assert not ref["additive_ell"] and not ref["likelihood_difference"]
            continue
        assert ref["status"] == "comparable" and ref["sample_check"] == "counts_match_ids_unavailable"
        assert ref["n_slider"] == ref["n_additive"]
        assert ref["n_common_snps"] == ref["n_snps_slider"] == ref["n_snps_additive"]
        assert close(ref["likelihood_difference"], 2 * (float(ref["slider_ell"]) - float(ref["additive_ell"])))
    assert seen == set(targets)

    found = set()
    for row in read(folder / "agreement_cs.csv"):
        if pair(row) not in targets:
            continue
        assert row["model"] in ("slider", "additive")
        model = method if row["model"] == "slider" else "additive"
        key = (*pair(row), model, row["cs"])
        assert key not in found
        found.add(key)
        ref = sets[key]
        for col in ("lead_snp", "component", "n_snps"):
            assert row[col] == ref[col], (key, col)
        for col in ("purity", "lead_pip"):
            assert close(row[col], ref[col]), (key, col)
        members = set(row["members"].split(";"))
        assert len(members) == int(ref["n_snps"]) and ref["lead_snp"] in members
    assert found == {k for k in sets if k[2] in ("additive", method)}
    counts = Counter(k[:3] for k in found)
    for k in targets:
        r = regions[k, method]
        assert counts[(*k, method)] == int(r["n_cs_slider"])
        assert counts[(*k, "additive")] == int(r["n_cs_additive"] or 0)


def validate(out):
    csv.field_size_limit(16 * 1024 * 1024)
    targets = index(read(NATIVE / "targets.csv"), pair)
    assert targets == index(read(PREVIOUS / "targets.csv"), pair)
    regions = index(read(NATIVE / "regions.csv"), lambda r: (pair(r), r["method"]))
    sets = index(read(NATIVE / "sets.csv"), cs)
    assert len(targets) == 419 and len(sets) == 1951
    assert (NATIVE / "COMPLETE").read_text().splitlines()[:2] == [
        f"targets {len(targets)}", f"sets {len(sets)}"]
    assert set(regions) == {(k, method) for k in targets for method in PRIORS}
    for method in PRIORS:
        verify_scan(method, targets, regions, sets)
    for k in targets:
        assert regions[k, "npmle"]["additive_ell"] == regions[k, "unimodal"]["additive_ell"]

    previous = index((r for r in read(PREVIOUS / "components.csv") if pair(r) in targets), cs)
    assert set(previous) == {k for k in sets if k[:2] != MISSING}
    evidence = []
    for key, row in sets.items():
        m = row["model"]
        k = pair(row)
        assert row["lbf_status"] == "ok"
        assert (float(row["purity"]) > .5) == (row["high_purity"] == "TRUE")
        ref = regions[k, "npmle" if m == "additive" else m]
        n_var = int(ref["n_snps_additive" if m == "additive" else "n_snps_slider"])
        alpha = float(row["lead_alpha"])
        variable, component = float(row["lead_lbf"]), float(row["component_lbf"])
        assert 0 < alpha <= 1 and math.isfinite(variable) and math.isfinite(component)
        # Equal SNP prior. Legacy SuSiE adds sqrt(machine epsilon) per weight
        # in its component log normalizer. Keep the saved value unchanged.
        offset = math.log1p(n_var * math.sqrt(sys.float_info.epsilon)) if m == "additive" else 0
        implied = variable - math.log(n_var * alpha) + offset
        assert close(component, implied), key
        reconstructed = difference = ""
        if k != MISSING:
            prior = previous[key]
            assert prior["lead_snp"] == row["lead_snp"] and prior["component"] == row["component"]
            reconstructed = prior["component_logbf_uniform"]
            if reconstructed:
                difference = component - float(reconstructed)
                assert close(difference, offset), key
        evidence.append(dict(row, tested_snps=n_var, reconstructed_uniform_lbf=reconstructed,
                             saved_minus_reconstructed=difference, legacy_offset=offset,
                             status=ref["status"], sample_check=ref["sample_check"]))
    save(out / "evidence.csv", evidence)
    counts = []
    for m in ("additive", *PRIORS):
        rows = [r for r in evidence if r["model"] == m]
        dual = [r for r in rows if r["reconstructed_uniform_lbf"]]
        d = [float(r["likelihood_difference"]) for r in regions.values()
             if r["method"] == m and r["status"] == "comparable"]
        counts.append(dict(model=m, sets=len(rows), high_purity=sum(r["high_purity"] == "TRUE" for r in rows),
                           dual_source=len(dual), max_abs_difference=max(abs(r["saved_minus_reconstructed"]) for r in dual),
                           max_abs_corrected_difference=max(abs(r["saved_minus_reconstructed"] - r["legacy_offset"]) for r in dual),
                           paired_regions=len(d) if d else "", positive_D=sum(x > 0 for x in d) if d else "",
                           median_D=statistics.median(d) if d else ""))
    save(out / "counts.csv", counts)
    records = []
    for p in sorted(INPUTS):
        with p.open("rb") as f:
            records.append(dict(path=p.as_posix(), sha256=hashlib.file_digest(f, "sha256").hexdigest()))
    save(out / "inputs.csv", records)
    print(f"Validated {len(targets)} targets, {len(sets)} case CSs and {sum(x['dual_source'] for x in counts)} reconstructions.")


if __name__ == "__main__":
    label, = sys.argv[1:]
    if not __debug__ or not re.fullmatch("[a-z0-9_]+", label):
        raise ValueError("Use Python without -O and a fresh run ID.")
    output = ROOT / label
    if output.exists():
        raise FileExistsError(output)
    with TemporaryDirectory(dir=ROOT) as tmp:
        stage = Path(tmp) / label
        stage.mkdir()
        validate(stage)
        stage.rename(output)
