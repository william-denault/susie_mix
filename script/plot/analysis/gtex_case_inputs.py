"""Shared, pinned evidence sources for the GTEx case galleries."""
import csv
import math
from pathlib import Path

SUMMARY = Path("summary/analysis")
FOCAL = SUMMARY / "focal_loci_66173564_01"
COMBINED = SUMMARY / "validated_lbf_66173564_01"
EXTRA = (COMBINED / "COMPLETE").is_file()
if not EXTRA and (SUMMARY / "case_lbf_66173564" / "sets.csv").exists():
    raise RuntimeError("Validate the second export with validate_lbf_plus.py before rendering.")
SAVED = COMBINED if EXTRA else SUMMARY / "case_lbf_66127123"
EVIDENCE = (COMBINED if EXTRA else SUMMARY / "validated_lbf_66127123_01") / "evidence.csv"
N_PAIRS, N_COMPONENTS = (431, 2012) if EXTRA else (419, 1951)
N_REGIONS, N_SAVED, N_RECON = (369, 745, 210) if EXTRA else (362, 730, 211)
assert (SAVED / "COMPLETE").read_text().splitlines()[:2] == [
    f"targets {N_PAIRS}", f"sets {N_COMPONENTS}"]

PRIORS = ("npmle", "unimodal")
AUDITS = {m: Path("slider_fit_npmle_unimod/summaries") / m /
          "vs_susie1.0/agreement_likelihood_audit.csv" for m in PRIORS}
DNASE = (Path("enrichment/comparison/mix18_segdup") /
         "e1997c7d83caa2c6e82a0fcef191cbf6/tables/all/cs_scores.csv")


def fit_scores(wanted):
    """Use both fits even if one has no CS passing the display threshold."""
    scores = {key: dict.fromkeys(PRIORS) for key in wanted}
    for method, path in AUDITS.items():
        with path.open(encoding="utf-8-sig", newline="") as f:
            raw = csv.reader(f)
            header = next(raw)
            assert header[:2] == ["gene", "tissue"]
            for fields in raw:
                key = fields[0], fields[1]
                if key not in scores:
                    continue
                r = dict(zip(header, fields))
                if r["likelihood_difference"] in ("", "NA"):
                    continue
                assert scores[key][method] is None
                assert int(r["n_additive"]) == int(r["n_slider"])
                d = float(r["likelihood_difference"])
                assert math.isfinite(d)
                scores[key][method] = d
    with (SAVED/"regions.csv").open(encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            key = r["gene"], r["tissue"]
            if key in scores and r["status"] == "comparable":
                d = scores[key][r["method"]]
                assert d is not None and abs(d-float(r["likelihood_difference"])) < 1e-6
    return scores
