"""Offline integrity and PLINK handoff tests with synthetic donors and archives."""
import hashlib
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
from urllib.parse import urlsplit

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import prepare_gwas_ld as ld


def digest(data):
    return hashlib.sha256(data).hexdigest()


class TestPanel(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.raw = self.root / "raw/ld"
        self.out = self.root / "derived/ld"
        self.ids = [f"T{i:04}" for i in range(3202)]
        psam = "#IID\tPAT\tMAT\tSEX\tSuperPop\tPopulation\n"
        psam += "".join(f"{iid}\t0\t0\t1\t{'EUR' if i < 633 else 'AFR'}\tX\n"
                        for i, iid in enumerate(self.ids))
        king = "#IID\n" + "\n".join(self.ids[525:1154]) + "\n"
        self.data = {ld.PSAM: psam.encode(), ld.KING: king.encode()}
        self.keep = ("\n".join(self.ids[:525]) + "\n").encode()
        metadata = {name: (f"https://example.org/{name}", len(data), digest(data))
                    for name, data in self.data.items()}
        archives = {}
        for chrom in (1, 2):
            archives[chrom] = ("genotypes", 5, "variants", 5)
            self.data[f"chr{chrom}_hg38.pgen.zst"] = b"\x28\xb5\x2f\xfdG"
            self.data[f"chr{chrom}_hg38_noannot.pvar.zst"] = b"\x28\xb5\x2f\xfdV"
        for name, value in [("ARCHIVES", archives), ("IID_DIGEST", digest(self.keep)),
                            ("METADATA", metadata), ("urlopen", self.fake_open)]:
            ctx = patch.object(ld, name, value)
            ctx.start()
            self.addCleanup(ctx.stop)
        self.downloads = []
        cmd = patch.object(ld.subprocess, "run", side_effect=self.fake_run)
        self.calls = cmd.start()
        self.addCleanup(cmd.stop)

    def fake_open(self, url, timeout):
        name = Path(urlsplit(url).path).name
        self.downloads.append(name)
        response = io.BytesIO(self.data[name])
        response.status = 200
        response.geturl = lambda: url
        return response

    def fake_run(self, cmd, check):
        self.assertTrue(check)
        self.assertEqual(cmd[0], "plink2")
        if cmd[1] == "--zst-decompress":
            cmd[-1].write_bytes(b"genotypes")
            return
        self.assertEqual(cmd[cmd.index("--pgen") + 1].read_bytes(), b"genotypes")
        self.assertEqual(cmd[cmd.index("--keep") + 1].read_bytes(), b"#IID\n" + self.keep)
        self.assertEqual(cmd[cmd.index("--set-all-var-ids") + 1], "@:#:$r:$a")
        self.assertIn("--nonfounders", cmd)
        self.assertIn("--snps-only", cmd)
        prefix = cmd[cmd.index("--out") + 1]
        chrom = cmd[cmd.index("--chr") + 1]
        prefix.with_suffix(".fam").write_text("".join(f"0 {iid} 0 0 1 -9\n" for iid in self.ids[:525]))
        cm = "0 " if chrom == "1" else ""
        prefix.with_suffix(".bim").write_text(f"{chrom} chr{chrom}:100:A:C {cm}100 C A\n")
        prefix.with_suffix(".bed").write_bytes(b"\x6c\x1b\x01" + bytes(132))
        prefix.with_suffix(".log").write_text("synthetic\n")

    def test_staging_and_reuse(self):
        with self.assertRaises(FileNotFoundError):
            ld.prepare(self.root, 1, "plink2", offline=True)
        ld.prepare(self.root, 1, "plink2", download_only=True)
        marker = self.out / "chr1.READY"
        self.assertFalse(marker.exists())
        self.calls.assert_not_called()
        ld.prepare(self.root, 1, "plink2", offline=True)
        receipt = json.loads(marker.read_bytes())
        self.assertEqual(receipt["identity"]["samples"], 525)
        self.assertEqual(receipt["identity"]["build"], "GRCh38")
        self.assertEqual(receipt["outputs"]["chr1.bed"], ld.sha(self.out / "chr1.bed"))
        self.assertEqual(receipt["variants"], 1)
        ld.prepare(self.root, 1, "plink2", offline=True)
        self.assertEqual(self.calls.call_count, 2)
        self.assertEqual(len(self.downloads), 4)
        ld.prepare(self.root, 2, "plink2")
        self.assertEqual(len(self.downloads), 6)
        for name, data in self.data.items():
            self.assertEqual((self.raw / name).read_bytes(), data)
            saved = json.loads((self.raw / (name + ".json")).read_bytes())
            self.assertEqual(saved["sha256"], digest(data))
            self.assertTrue(saved["recorded_utc"])

    def test_cache_mismatch_fails_closed(self):
        ld.prepare(self.root, 1, "plink2")
        bed = self.out / "chr1.bed"
        bed.write_bytes(b"truncated")
        with self.assertRaisesRegex(ValueError, "Cached LD panel"):
            ld.prepare(self.root, 1, "plink2")
        raw = self.raw / "chr1_hg38.pgen.zst"
        raw.write_bytes(raw.read_bytes()[:4] + b"X")
        with self.assertRaisesRegex(ValueError, "SHA256"):
            ld.prepare(self.root, 1, "plink2")
        self.assertEqual(len(self.downloads), 4)

    def test_wrong_samples_and_duplicates(self):
        ld.prepare(self.root, 1, "plink2")
        with self.assertRaisesRegex(ValueError, "sample set"):
            ld.validate(self.out / "chr1", 1, set(self.ids[1:526]))
        with (self.out / "chr1.bim").open("a") as f:
            f.write("1 1:100:C:A 0 100 A C\n")
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            ld.validate(self.out / "chr1", 1, set(self.ids[:525]))

    def test_pedigree_and_donor_checksum(self):
        ld.prepare(self.root, 1, "plink2", download_only=True)
        path = self.raw / ld.PSAM
        for old, new in [("T0000\t0", "T0000\tT0001"), ("T0000", "T9999")]:
            path.write_bytes(self.data[ld.PSAM].replace(old.encode(), new.encode(), 1))
            with self.assertRaisesRegex(ValueError, "donor list"):
                ld.eur_samples(self.raw)


class TestSources(unittest.TestCase):
    def test_complete_panel(self):
        self.assertEqual(set(ld.ARCHIVES), set(range(1, 23)))
        files = {name: spec for chrom in ld.ARCHIVES for name, spec in ld.sources(chrom).items()
                 if name not in ld.METADATA}
        self.assertEqual(len(files), 44)
        self.assertEqual(sum(spec[1] for spec in files.values()), 3502049158)
        for name, (url, _, _) in files.items():
            self.assertEqual(Path(urlsplit(url).path).name, name)


if __name__ == "__main__":
    unittest.main()
