"""Offline integration test against the released GWAS parser with scratch inputs."""
import json
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
from install import CHAINS, ENGINE, HERE, install


class ChainImport(unittest.TestCase):
    def setUp(self):
        scratch = TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.root = Path(scratch.name)
        self.folder = self.root / "raw/chains"
        self.folder.mkdir(parents=True)
        self.hg19 = self.folder / "hg19ToHg38.over.chain.gz"
        no_web = patch("urllib.request.urlopen", side_effect=AssertionError("Network call"))
        no_web.start()
        self.addCleanup(no_web.stop)

    def test_enrichment_file_and_rerun(self):
        shutil.copyfile(HERE / "source" / self.hg19.name, self.hg19)
        stamp = self.hg19.stat().st_mtime_ns
        install(self.root)
        self.assertEqual(stamp, self.hg19.stat().st_mtime_ns)
        sys.path.insert(0, str(ENGINE))
        import prepare_gwas_stats as stats
        for build, (md5, digest) in CHAINS.items():
            name = build + "ToHg38.over.chain.gz"
            url = f"https://hgdownload.soe.ucsc.edu/goldenPath/{build}/liftOver/{name}"
            path, receipt = stats.original(dict(url=url, md5=md5), self.folder)
            self.assertEqual(receipt["sha256"], digest)
            self.assertEqual(path.name, name)
            self.assertTrue(stats.io_gwas.ChainMap(path, stats.ALL_AUTOSOMES).bins)
        before = {p.name:(p.stat().st_mtime_ns,p.read_bytes()) for p in self.folder.glob("*.gz*") if p.suffix != ".lock"}
        install(self.root)
        self.assertEqual(len(before),4)
        for name, old in before.items():
            p = self.folder/name
            self.assertEqual(old,(p.stat().st_mtime_ns,p.read_bytes()))

    def test_empty_cache_and_conflict(self):
        install(self.root)
        receipt = self.hg19.with_suffix(".gz.json")
        old = json.loads(receipt.read_text())
        old["url"]="changed"
        receipt.write_text(json.dumps(old))
        with self.assertRaises(ValueError):
            install(self.root)
        self.assertEqual(json.loads(receipt.read_text())["url"],"changed")

    def test_unexpected_file_preserved(self):
        self.hg19.write_bytes(b"unverified")
        with self.assertRaises(ValueError):
            install(self.root)
        self.assertEqual(self.hg19.read_bytes(),b"unverified")
        self.assertFalse(self.hg19.with_suffix(".gz.json").exists())


if __name__ == "__main__":
    unittest.main()
