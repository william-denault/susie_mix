"""Offline tests. Run with python3 -B tests/test_prepare_followup_tracks.py."""

import csv
import gzip
import hashlib
import io
from pathlib import Path
import shutil
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import prepare_followup_tracks as tracks
import build_followup_bundle as bundle


def response(data, url):
    raw = gzip.compress(data)
    stream = io.BytesIO(raw)
    stream.headers = {"Content-Length": str(len(raw))}
    stream.geturl = lambda: url
    stream.status = 200
    return stream


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as source:
        return list(csv.DictReader(source))


class StarterTracks(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    @patch.object(tracks, "urlopen")
    def test_manifest_and_hashes(self, fetch):
        def fake(url, timeout):
            self.assertTrue(url.startswith("https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/"))
            prefix = b"" if "phastCons" in url else b"585\t"
            return response(prefix + b"chr1\t0\t13\tdata\n" + prefix + b"chrX\t7\t9\n", url)

        fetch.side_effect = fake
        data = self.root / "data/slider_enrichment_coloc"
        existing = data / "raw/gwas/crohn/original.gz"
        existing.parent.mkdir(parents=True)
        existing.write_bytes(b"untouched")
        with patch.object(tracks, "PROJECT", self.root.resolve()):
            manifest = tracks.prepare(data)
        self.assertEqual(fetch.call_count, 3)
        self.assertEqual(existing.read_bytes(), b"untouched")
        self.assertEqual(manifest, data.resolve() / "annotations.csv")
        rows = read_csv(manifest)
        raw = data / "raw/annotations/ucsc_hg38"
        derived = data / "derived/annotations/ucsc_hg38"
        provenance = read_csv(raw / "provenance.csv")
        self.assertEqual(len(rows), 3)
        self.assertEqual({p["bin_prefix"] for p in provenance}, {"0", "1"})
        hashed = {data / "annotations.csv", raw / "provenance.csv"}
        for row, meta in zip(rows, provenance):
            self.assertEqual(row["annotation"], meta["annotation"])
            self.assertEqual((row["format"], row["tissue"], row["missing"], row["build"]),
                             ("bed", "*", "zero", "GRCh38"))
            bed = data / row["path"]
            self.assertEqual(bed, derived / meta["bed"])
            self.assertEqual(bed.read_bytes(), b"chr1\t0\t13\nchrX\t7\t9\n")
            self.assertEqual(meta["intervals"], "2")
            for field, directory in (("bed", derived), ("source", raw)):
                path = directory / meta[field]
                hashed.add(path)
                digest = hashlib.sha256(path.read_bytes()).hexdigest()
                self.assertEqual(digest, meta[field + "_sha256"])
        self.assertEqual(set((data / "TRACK_SHA256SUMS.txt").read_text().splitlines()),
                         {f"{hashlib.sha256(p.read_bytes()).hexdigest()}  "
                          f"{p.relative_to(self.root).as_posix()}" for p in hashed})
        manifest.write_text("custom")
        with self.assertRaises(FileExistsError):
            tracks.prepare(data)
        self.assertEqual(manifest.read_text(), "custom")
        self.assertEqual(fetch.call_count, 3)

    @patch.object(tracks, "urlopen")
    def test_v1_cache_is_verified_and_remapped(self, fetch):
        fetch.side_effect = lambda url, timeout: response(b"chr1\t3\t4\n", url)
        with patch.object(tracks, "PROJECT", self.root.resolve()):
            data = self.root / "data/slider_enrichment_coloc"
            manifest = tracks.prepare(data)
        cache = self.root / "legacy"
        old = cache / "ucsc_hg38"
        shutil.copytree(data / "raw/annotations/ucsc_hg38", old)
        for bed in (data / "derived/annotations/ucsc_hg38").glob("*.bed"):
            shutil.copyfile(bed, old / bed.name)
        (cache / "annotations.csv").write_bytes(
            manifest.read_bytes().replace(b"derived/annotations/", b""))
        extra = bundle.track_files(cache)
        self.assertEqual(len(extra), 9)
        for name, payload in extra.items():
            actual = payload.read_bytes() if isinstance(payload, Path) else payload
            self.assertEqual(actual, (self.root / name).read_bytes())
        for pattern in ("*.txt.gz", "*.bed"):
            path = next(old.glob(pattern))
            original = path.read_bytes()
            path.write_bytes(b"damaged")
            with self.assertRaisesRegex(ValueError, "digest mismatch"):
                bundle.track_files(cache)
            path.write_bytes(original)

    @patch.object(tracks, "urlopen")
    def test_bad_or_partial_track_never_published(self, fetch):
        for bad in (b"", b"bad", b"chr1\t0\t0\n", b"chrX\t-1\t7\n",
                    b"1\tchr2\t9\t12\nchr2\t3\t7\n"):
            with self.subTest(data=bad):
                fetch.side_effect = [response(b"chr1\t3\t4\n", "https://example.org/1"),
                                     response(bad, "https://example.org/2")]
                with self.assertRaises(ValueError):
                    tracks.prepare(self.root)
                self.assertEqual(list(self.root.iterdir()), [])


if __name__ == "__main__":
    unittest.main()
