"""Offline tests. Run directly with Python 3.9+ from the project root."""
import os
from pathlib import Path
import ssl
import tempfile
import unittest
from unittest.mock import patch, MagicMock
from urllib.error import URLError
from urllib.parse import urlsplit
import zipfile
import hashlib
import shutil

import check
import prepare_mpra as mpra


class TestHTTPS(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        env = patch.dict(os.environ, {}, clear=True)
        env.start()
        self.addCleanup(env.stop)

    def test_default_targets_and_cached_run(self):
        targets = list(check.needs(self.root))
        self.assertEqual([k for k, *_ in targets], [
            "ad", "crohn", "platelet_count", check.ld.PSAM, check.ld.KING, "chr22_hg38.pgen.zst"])
        for trait, url, *_ in targets[:3]:
            dest = self.root / "raw/gwas" / trait
            dest.mkdir(parents=True)
            (dest / (Path(urlsplit(url).path).name + ".json")).touch()
        raw = self.root / "raw/ld"
        raw.mkdir()
        for chrom in range(1, 23):
            for name in check.ld.sources(chrom):
                (raw / name).touch()
        self.assertEqual(list(check.needs(self.root)), [])

    def test_certificate_retry_checks_all_sources(self):
        targets = list(check.needs(self.root))[:2]
        bad = URLError(ssl.SSLCertVerificationError("missing issuer"))
        with patch.object(check, "ca_files", return_value=["", "/system/ca"]), \
                patch.object(check, "probe", side_effect=[None, bad, None, None]) as test:
            self.assertEqual(check.choose(targets), "/system/ca")
            self.assertEqual(test.call_count, 4)
            self.assertEqual(os.environ["SSL_CERT_FILE"], "/system/ca")
        with patch.object(check, "ca_files", return_value=[""]), \
                patch.object(check, "probe", side_effect=bad):
            with self.assertRaisesRegex(RuntimeError, "Certificate verification failed"):
                check.choose(targets)

    def test_reject_substitution(self):
        for content, url in [(b"<html>", "https://example.org/data"),
                             (b"\x1f\x8b", "http://example.org/data")]:
            response = MagicMock(status=200)
            response.geturl.return_value = url
            response.read.return_value = content
            with patch.object(check, "urlopen") as op:
                op.return_value.__enter__.return_value = response
                with self.assertRaises(ValueError):
                    check.probe("https://example.org/data", b"\x1f\x8b", None)

    def test_overlay_original_submission(self):
        names = ["slider_gwas_submitted_65386425_code.zip", "slider_gwas_r_midway3.zip",
                 "slider_gwas_https_midway3.zip"]
        for name in names:
            with zipfile.ZipFile(Path("output") / name) as z:
                z.extractall(self.root)
        runtime = Path("slider_fit_npmle_unimod/runtime")
        (self.root / runtime).mkdir(parents=True)
        for name in ["slider_em_utils.R", "agreement_functions.R"]:
            shutil.copyfile(runtime / name, self.root / runtime / name)
        rel = self.root / "script/analysis_slider_npmle_unimod"
        for file in ["FOLLOWUP_SHA256SUMS.txt", "gwas_r/SHA256SUMS.txt", "gwas_https/SHA256SUMS.txt"]:
            for line in (rel / file).read_text().splitlines():
                digest, path = line.split("  ")
                self.assertEqual(hashlib.sha256((self.root / path).read_bytes()).hexdigest(), digest)
        root = self.root / "data/slider_enrichment_coloc"
        with patch.object(mpra, "urlopen", side_effect=AssertionError("unexpected network access")):
            mpra.prepare(root, offline=True)
            mpra.prepare(root)
        self.assertEqual((root / "mpra_annotations.csv").read_bytes(),
                         Path("output/slider_mpra_check/mpra_annotations.csv").read_bytes())
        for line in (root / mpra.DERIVED / "SHA256SUMS.txt").read_text().splitlines():
            digest, path = line.split("  ")
            self.assertEqual(hashlib.sha256((Path("output/slider_mpra_check") / path).read_bytes()).hexdigest(), digest)


if __name__ == "__main__":
    unittest.main()
