"""No internet or data download required."""
import csv
import hashlib
import io
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import prepare_mpra as mpra


def read(path, sep=","):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter=sep))


class TestMPRA(unittest.TestCase):
    def setUp(self):
        self.rows = [
            ["chr1_20_C_T", "0", "-0.4", 1, "", "", "Tier 1"],
            ["chr1_21_A_AT", ".002", ".3", 2, "", "", "Tier 2"],
            ["chr1_22_A_G", ".94", "0", 3, "", "", "None"],
            ["chrX_24_A_-", ".8", ".04", 4, "", "", "None"],
            ["chr1_23_T_A", "", "", 5, "", "", "None"],
            ["poscon_rep1", "", "", 6, "", "", "None"],
        ]
        data = mpra.table(mpra.COLUMNS, self.rows, "\t")
        self.sources = {"readme.txt": b"example", "K562.tsv": data, "HepG2.tsv": data}
        self.files = {k: (k, hashlib.sha256(v).hexdigest()) for k, v in self.sources.items()}
        cells = {k: (v[0], (4, 1, 1), (3, 1, 1)) for k, v in mpra.CELLS.items()}
        default = tempfile.TemporaryDirectory()
        self.root = Path(default.name)
        self.addCleanup(default.cleanup)
        for name, values in [("FILES", self.files), ("CELLS", cells)]:
            ctx = patch.object(mpra, name, values)
            ctx.start()
            self.addCleanup(ctx.stop)

    def response(self, url, timeout):
        response = io.BytesIO(self.sources[url.split("=")[-1]])
        response.geturl = lambda: url
        response.status = 200
        return response

    def test_manifest_and_denominator(self):
        with patch.object(mpra, "urlopen", side_effect=self.response) as download:
            with self.assertRaises(FileNotFoundError):
                mpra.prepare(self.root, offline=True)
            mpra.prepare(self.root)
            mpra.prepare(self.root, offline=True)
            self.assertEqual(download.call_count, 3)
        manifest = read(self.root / "mpra_annotations.csv")
        self.assertEqual(len(manifest), 4)
        for entry in manifest:
            self.assertEqual(entry["missing"], "unknown")
            self.assertEqual(entry["format"], "variants")
            self.assertEqual(entry["build"], "GRCh38")
            self.assertEqual(entry["tissue"], "Blood" if "k562" in entry["annotation"] else "Liver")
            data = read(self.root / entry["path"])
            positives = {r["snp"] for r in data if r["value"] == "1"}
            self.assertEqual(positives, {"chr1_20_C_T_b38"} if entry["annotation"].endswith("tier1")
                             else {"chr1_20_C_T_b38", "chr1_21_A_AT_b38"})
            self.assertEqual(data[-1], {"snp": "chr1_22_A_G_b38", "value": "0"})
            self.assertEqual(len(data), 3)
        audit = read(self.root / mpra.DERIVED / "K562_tested.tsv", "\t")
        self.assertEqual(len(audit), 4)
        self.assertEqual(audit[-1]["compatible"], "0")
        self.assertEqual(audit[-1]["variant_hg38"], "chrX_24_A_-")
        raw = self.root / "raw/annotations/mpra/MPRA_Wang_et_al_K562.tsv"
        self.assertEqual(raw.read_bytes(), self.sources["K562.tsv"])
        raw.write_bytes(b"edited")
        with self.assertRaisesRegex(ValueError, "SHA-256"):
            mpra.prepare(self.root, offline=True)

    def test_wrong_file_or_interstitial(self):
        self.sources["K562.tsv"] = b"<html>download unavailable</html>"
        with patch.object(mpra, "urlopen", side_effect=self.response):
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                mpra.prepare(self.root)
        self.assertFalse((self.root / "mpra_annotations.csv").exists())
        self.assertFalse((self.root / "raw/annotations/mpra/MPRA_Wang_et_al_K562.tsv").exists())

    def test_invalid_measurements(self):
        for record in [self.rows[0], ["chr1_26_T_A", "NaN", "0", 7, "", "", "None"],
                       ["chr1_26_T_A", ".05", "0", 7, "", "", "unknown"]]:
            with self.assertRaisesRegex(ValueError, "Invalid or repeated"):
                mpra.measured(mpra.table(mpra.COLUMNS, self.rows + [record], "\t"))


if __name__ == "__main__":
    unittest.main()
