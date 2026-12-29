"""Build the independent RCC follow-up release from the local project."""
from pathlib import Path
from hashlib import sha256
import zipfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
COLOC = ROOT / "script/analysis/colocalization/mix18"
NAME = "mix18_followup"
FILES = {
    **{f: HERE / f for f in "driver.R inputs.R cs.R member.R assay.R extras.R pack.py README.md".split()},
    **{f: COLOC / f for f in "mix_coloc.R mix_summary.R cache.R mask.R".split()},
    "run.sh": ROOT / "job/enrichment/mix18_followup.sh",
}
EXTERNAL = """
script/analysis_slider_npmle_unimod/followup_fits.R
script/analysis_slider_npmle_unimod/followup_inputs.R
script/analysis_slider_npmle_unimod/followup_coloc.R
slider_fit_npmle_unimod/runtime/slider_em_utils.R
slider_fit_npmle_unimod/runtime/agreement_functions.R
script/generate_summary/susie_mix/mix_snp.R
script/generate_summary/susie_mix/mix_tracks.R
script/analysis/generate_summary_results.R
script/analysis/em_analysis_utils.R
script/scan_tissue_attempt/em_utils.R
""".split()


def build():
    content = {NAME + "/" + f: path.read_bytes().replace(b"\r\n", b"\n")
               for f, path in FILES.items()}
    inputs = {**content, **{p: (ROOT / p).read_bytes() for p in EXTERNAL}}
    manifest = "".join(sha256(v).hexdigest() + "  " + k + "\n"
                       for k, v in sorted(inputs.items()))
    content[NAME + "/SHA256SUMS"] = manifest.encode("ascii")
    path = ROOT / (NAME + ".zip")
    with zipfile.ZipFile(path, "w") as z:
        for name, data in sorted(content.items()):
            info = zipfile.ZipInfo(name, date_time=(2026, 12, 22, 0, 0, 0))
            info.create_system = 3
            info.external_attr = (0o100755 if name.endswith(".sh") else 0o100644) << 16
            z.writestr(info, data, zipfile.ZIP_DEFLATED)
    with zipfile.ZipFile(path) as z:
        assert not z.testzip()
        for f, data in content.items():
            assert z.read(f) == data
    print(path, path.stat().st_size, "bytes", sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    build()
