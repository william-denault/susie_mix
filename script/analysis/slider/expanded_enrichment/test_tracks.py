"""Run with Python 3.9+ from the extracted project root, offline."""
import csv
import gzip
import json
import tempfile
import unittest
from pathlib import Path

import tracks


class Inputs(unittest.TestCase):
    def test_manifest(self):
        rows = json.loads(tracks.ENCODE.read_text())
        self.assertEqual(len(rows), 25)
        self.assertEqual(sum(r["assays"] == 4 for r in rows), 19)
        self.assertEqual(len({r["tissue"] for r in rows}), 25)
        self.assertEqual(sum(r["bytes"] for r in rows), 813505705)
        for r in rows:
            self.assertTrue(r["url"].startswith("https://www.encodeproject.org/files/"))
            self.assertEqual(len(r["md5"]), 32)

    def test_mpra(self):
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp)
            panel = list(tracks.siraj(dest))
            self.assertTrue(all(r["missing"] == "unknown" for r in panel))
            with (dest / "siraj_emvar.csv").open() as f:
                rows = list(csv.DictReader(f))
            self.assertEqual(len(rows), 134772)
            self.assertEqual({r["value"] for r in rows}, {"0", "1"})

    def test_encode(self):
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp)
            src = dest / "a.gz"
            row = {"assays": 4, "accession": "a", "tissue": "Muscle"}
            with gzip.open(src, "wt") as f:
                for n, label in enumerate(("Low-DNase", "CA-CTCF", "PLS", "pELS", "dELS")):
                    f.write(f"chr2\t{n}\t{n+1}\tX\t0\t.\t0\t0\t0\t{label}\tAll-data/Full-classification\n")
            files, counts = tracks.encode_tracks(row, src, dest)
            self.assertEqual(sum(counts.values()), 5)
            self.assertEqual(len(Path(files[0]["path"]).read_text().splitlines()), 4)
            self.assertEqual(Path(files[1]["path"]).read_text(), "chr2\t2\t3\n")
            with self.assertRaises(ValueError):
                tracks.fetch(dict(accession="bad", bytes=5, md5="0"*32),
                             self.bad_cache(dest))

    @staticmethod
    def bad_cache(dest):
        (dest/"bad.bed.gz").write_bytes(b"abcde")
        return dest


if __name__ == "__main__":
    unittest.main()
