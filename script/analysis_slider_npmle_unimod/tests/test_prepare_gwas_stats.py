"""Offline GWAS preparation tests. Run python3 -B tests/test_prepare_gwas_stats.py."""
import csv
import gzip
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from email.message import Message
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import prepare_gwas_stats as stats


def response(raw):
    data = io.BytesIO(raw)
    data.status = 200
    data.headers = Message()
    data.headers["Content-Length"] = str(len(raw))
    data.geturl = lambda: "https://example.org/trait.tsv.gz?private=hidden"
    return data


class GWAS(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.src = stats.registry()["crohn"].copy()
        self.src["md5"] = None
        self.src["url"] = "https://example.org/trait.tsv.gz"
        header = "\t".join(self.src["columns"].values())
        # Mixed missing and blank values, deliberately nonsignificant P values.
        self.tsv = header + "\n" + "".join(f"{c}\t11\tA\tC\t0.02\t0.05\t\t0.69\n" for c in stats.CHROMS)
        self.path = self.root / "local.gz"
        self.path.write_bytes(gzip.compress(self.tsv.encode()))

    def test_download_only_then_reuse(self):
        raw = self.path.read_bytes()
        with patch("urllib.request.urlopen", return_value=response(raw)) as fetch:
            path = stats.prepare(self.root, self.src, download_only=True)
            self.assertEqual(path, self.root / "raw/gwas/crohn/trait.tsv.gz")
            self.assertEqual(path.read_bytes(), raw)
            self.assertFalse((self.root / "derived/gwas/crohn").exists())
            out = stats.prepare(self.root, self.src)
            self.assertEqual(out, stats.prepare(self.root, self.src))
            self.assertEqual(fetch.call_count, 1)
        ready = out / "READY"
        self.assertEqual(ready.read_text().strip(), stats.io_gwas.checksum(out / "metadata.json"))
        meta = json.loads((out / "metadata.json").read_text())
        self.assertNotIn("private", meta["settings"]["original"]["final_url"])
        self.assertEqual(meta["counts"]["source_rows"], 22)
        self.assertEqual(len(meta["sha256_by_chr"]), 22)
        with (out / "chr22.tsv").open() as f:
            row = next(csv.DictReader(f, delimiter="\t"))
        self.assertEqual(list(row), stats.io_gwas.FIELDS)
        self.assertEqual(row["eaf"], "NA")
        self.assertEqual(float(row["n"]), self.src["n_fallback"])
        self.assertEqual(float(row["p"]), .69)
        (out / "chr17.tsv").write_text("changed")
        with self.assertRaisesRegex(ValueError, "chromosome output"):
            stats.prepare(self.root, self.src)
        path.write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError, "receipt changed"):
            stats.prepare(self.root, self.src)

    def test_changed_settings_and_source(self):
        stats.prepare(self.root, self.src, self.path)
        with self.assertRaisesRegex(ValueError, "Inputs changed"):
            stats.prepare(self.root, dict(self.src, n_fallback=50))
        self.path.write_bytes(b"replacement")
        with self.assertRaisesRegex(ValueError, "differs"):
            stats.prepare(self.root, self.src, self.path)

    def test_schema_and_chromosome_validation(self):
        with self.assertRaisesRegex(ValueError, "header"):
            stats.prepare(self.root, dict(self.src, columns=dict(beta="BETA")), self.path)
        self.assertFalse((self.root / "derived/gwas/crohn").exists())
        self.path.write_bytes(gzip.compress(self.tsv.replace("22\t11", "X\t11").encode()))
        with self.assertRaisesRegex(ValueError, "all autosomes"):
            stats.prepare(self.root, dict(self.src, trait_id="missing"), self.path)
        self.assertFalse((self.root / "derived/gwas/missing").exists())

    def test_md5_and_eligibility(self):
        with patch("urllib.request.urlopen", side_effect=AssertionError("Unexpected request")):
            with self.assertRaisesRegex(ValueError, "release MD5"):
                stats.prepare(self.root, dict(self.src, md5="a" * 32), self.path)
            self.assertFalse((self.root / "raw/gwas/crohn/local.gz").exists())
            for name in ("birth_weight_fetal", "pubertal_growth"):
                with self.assertRaisesRegex(ValueError, "ineligible"):
                    stats.prepare(self.root, stats.registry()[name])
            with self.assertRaisesRegex(ValueError, "authorized"):
                stats.prepare(self.root, stats.registry()["t2d"])

    def test_liftover_and_chain_reuse(self):
        chain = self.root / "chain.gz"
        rows = "".join(f"chain 10 chr{c} 1000 + 10 20 chr{c} 1000 - 880 890 {c}\n10\n\n"
                       for c in stats.CHROMS)
        chain.write_bytes(gzip.compress(rows.encode()))
        source = dict(self.src, build="GRCh37")
        out = stats.prepare(self.root, source, self.path, chain)
        with (out / "chr1.tsv").open() as f:
            row = next(csv.DictReader(f, delimiter="\t"))
        self.assertEqual((row["position"], row["effect_allele"], row["other_allele"]), ("120", "T", "G"))
        self.assertEqual(float(row["beta"]), .02)
        other = stats.prepare(self.root, dict(source, trait_id="second"), self.path)
        self.assertEqual((other / "chr1.tsv").read_bytes(), (out / "chr1.tsv").read_bytes())

    def test_all_eligible_schemas(self):
        seen = 0
        for name, s in stats.registry().items():
            if not stats.rss_eligible(s):
                continue
            with self.subTest(name=name):
                seen += 1
                row = dict(chromosome="3", position="402", effect_allele="a", other_allele="t",
                           n=1000, p=.8, eaf=.1, beta=.05, se=.2, info=.99)
                if s.get("split_coordinate"):
                    row["chromosome"] = row["position"] = "3:402"
                data = {col: str(row[key]) for key, col in s["columns"].items()}
                text = "##metadata\n" + " ".join(data) + "\n" + " ".join(data.values()) + "\n"
                self.path.write_bytes(gzip.compress(text.encode()))
                result = stats.harmonize(s, self.path, self.root, None)
                self.assertEqual(result["rows_by_chr"]["3"], 1)
                with (self.root / "chr3.tsv").open() as f:
                    first = next(csv.DictReader(f, delimiter="\t"))
                self.assertEqual(first["position"], "402")
                expected = 1000 * s.get("n_multiplier", 1) if "n" in s["columns"] else s["n_fallback"]
                self.assertEqual(float(first["n"]), expected)
        self.assertEqual(seen, 48)


if __name__ == "__main__":
    unittest.main()
