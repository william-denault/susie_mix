"""Synthetic fixture only. Never reads production rounds."""
import csv
from pathlib import Path
import tarfile
from tempfile import TemporaryDirectory
import unittest

import archive_online as archive


class TestArchive(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        parent = self.root / archive.OLD
        self.src = parent / "iteration_024"
        (self.src/"results").mkdir(parents=True)
        (self.src/"batches/how/empty").mkdir(parents=True)
        self.data = self.src/"batches/how/data"
        self.data.write_bytes(bytes(range(251))*5000)
        (self.src/".hidden").write_bytes(b"")
        self.dest = self.root/archive.OUTPUT/self.src.name
        self.ledger = parent/"iteration_summary.csv"
        self.ledger.write_text("iteration,status,completed,updates_planned,updates_completed\n"
                                "24,completed,TRUE,61,61\n25,completed,TRUE,61,61\n")

    def test_round(self):
        record = archive.archive_round(self.root, 24)
        self.assertEqual(record["files"], 2)
        self.assertEqual(record["directories"], 5)
        self.assertEqual(record["bytes"], self.data.stat().st_size)
        self.assertEqual(archive.archive_round(self.root, 24), record)
        stored = self.dest/(self.src.name+".tar.gz")
        with tarfile.open(str(stored)) as tar:
            name = self.data.relative_to(self.root).as_posix()
            self.assertEqual(tar.extractfile(name).read(), self.data.read_bytes())
            self.assertIn(self.src.relative_to(self.root).as_posix()+"/.hidden",tar.getnames())
        self.data.write_bytes(b"changed")
        with self.assertRaises(ValueError):
            archive.verify_tree(self.root,self.src,stored)
        stored.write_bytes(b"damaged")
        with self.assertRaises(ValueError):
            archive.archive_round(self.root,24)
        self.assertEqual(stored.read_bytes(),b"damaged")

    def test_rejections(self):
        for n in (-1,25,26):
            with self.assertRaises(ValueError):
                archive.archive_round(self.root,n)
        inside = self.src/"results/abc.rds"
        inside.write_bytes(b"dummy")
        with self.assertRaises(ValueError):
            archive.archive_round(self.root,24)
        self.assertEqual(inside.read_bytes(),b"dummy")
        self.ledger.write_text(self.ledger.read_text().replace("completed,TRUE","running,FALSE"))
        with self.assertRaisesRegex(ValueError,"live"):
            archive.archive_round(self.root,24)
        self.assertFalse(self.dest.exists())

    def test_preexisting(self):
        self.dest.mkdir(parents=True)
        (self.dest/"keep").write_text("old")
        with self.assertRaises(OSError):
            archive.archive_round(self.root,24)
        self.assertEqual((self.dest/"keep").read_text(),"old")


if __name__ == "__main__":
    unittest.main()
