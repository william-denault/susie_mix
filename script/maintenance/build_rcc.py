"""Rebuild the portable project audit and MIX scan tools from explicit sources."""
from pathlib import Path
from hashlib import sha256
from zipfile import ZipFile, ZIP_DEFLATED

FILES = """
README.md
AGENTS.md
results/README.md
job/README.md
job/generate_summary/mix18.sh
script/maintenance/README.md
script/maintenance/EM_HISTORY.md
script/maintenance/inventory.py
script/maintenance/legacy.py
script/maintenance/moves.csv
script/maintenance/layout.py
script/maintenance/organize.py
script/maintenance/archive_em.py
script/maintenance/rcc.py
script/maintenance/build_rcc.py
script/maintenance/tests/test_inventory.py
script/maintenance/tests/test_layout.py
script/generate_summary/susie_mix/README.md
script/generate_summary/susie_mix/mix_snp.R
script/generate_summary/susie_mix/mix_tracks.R
script/generate_summary/susie_mix/run_iteration18.R
script/generate_summary/susie_mix/tests/test_iteration18.R
script/generate_summary/susie_mix/tests/test_mix_snp.R
script/generate_summary/susie_mix/tests/test_verified_bed.R
script/analysis/em_analysis_utils.R
script/analysis/fit_mix_expression_plot_utils.R
script/analysis/generate_summary_results.R
script/scan_tissue_attempt/em_utils.R
script/scan_tissue_attempt/get_gene_annotations.R
script/plot/functions/purity_gain.R
script/plot/simulation/native_purity.R
script/simulation/small_delta/audit_native.R
""".split()


def build():
    root = Path(__file__).resolve().parents[2]
    files = {p:(root/p).read_bytes().replace(b"\r\n", b"\n") for p in FILES}
    files["script/maintenance/RCC_SHA256SUMS"] = "".join(
        "{}  {}\n".format(sha256(v).hexdigest(),k) for k,v in sorted(files.items())).encode()
    dest=root/"susie_project_rcc.zip"
    with ZipFile(str(dest),"w",ZIP_DEFLATED) as z:
        for k,v in sorted(files.items()):
            z.writestr(k,v)
    with ZipFile(str(dest)) as z:
        assert z.testzip() is None and all(z.read(k)==v for k,v in files.items())
    print(dest,len(files),"files",dest.stat().st_size,"bytes",sha256(dest.read_bytes()).hexdigest())

if __name__=="__main__":
    build()
