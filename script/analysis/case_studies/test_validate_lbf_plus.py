"""Regression tests for the conditional BF merge on the archived RCC fits.

Run from susie_mix with python -B script/analysis/case_studies/test_validate_lbf_plus.py.
"""
import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import validate_lbf_plus as plus


class NativeEvidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        csv.field_size_limit(16 * 1024 * 1024)
        cls.targets, cls.regions, cls.sets = plus.load_export(
            plus.NATIVE, plus.PREVIOUS, 419, dict(additive=423, npmle=775, unimodal=753))
        cls.recon = plus.index((r for r in plus.read(plus.PREVIOUS / "components.csv")
                                if plus.pair(r) in cls.targets), plus.cs)

    def test_original_evidence(self):
        expected = plus.index(plus.read(plus.BASE / "evidence.csv"), plus.cs)
        self.assertEqual(self.sets.keys(), expected.keys())
        for key, source in self.sets.items():
            row = plus.checked_evidence(source, self.regions, self.recon)
            self.assertEqual({k: str(v) for k, v in row.items()}, expected[key], key)

    def test_invalid_lbf_and_mismatched_lead(self):
        first = self.sets[next(iter(self.recon))]
        for field in ("component_lbf", "lead_lbf", "lead_alpha"):
            with self.subTest(field=field), self.assertRaises(AssertionError):
                bad = dict(first, **{field: str(float(first[field]) + .02)})
                plus.checked_evidence(bad, self.regions, self.recon)
        with self.assertRaises(AssertionError):
            plus.checked_evidence(dict(first, lead_snp="wrong"), self.regions, self.recon)
        with self.assertRaises(AssertionError):
            plus.index([first, first], plus.cs)

    def test_disjoint_targets(self):
        planned = plus.index(plus.read(plus.GAIN / "targets.csv"), plus.pair)
        self.assertEqual(len(planned), 12)
        self.assertTrue(self.targets.keys().isdisjoint(planned))
        self.assertEqual(plus.UNPAIRED & planned.keys(), {("KANK3", "Testis")})

    @unittest.skipUnless(plus.EXTRA.is_dir(), "RCC 66173564 has not been transferred")
    def test_merged(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp)
            plus.validate(out)
            rows = plus.index(plus.read(out / "evidence.csv"), plus.cs)
            self.assertEqual(len(rows), 2012)
            kank = [r for k, r in rows.items() if k[:2] == ("KANK3", "Testis")]
            self.assertEqual(len(kank), 4)
            self.assertTrue(all(r["status"] == "fit_unavailable" for r in kank))
            self.assertEqual({r["model"] for r in kank}, set(plus.PRIORS))
            self.assertEqual(sum(r["gene"] == "L1TD1" for r in rows.values()), 36)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable validation checks.")
    unittest.main()
