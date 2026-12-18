import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from index_followup_gwas import build_index, read_csv


class TestGWASIndex(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.analysis = self.root / "analysis_001"
        self.analysis.mkdir()
        self.out = self.root / "input files"
        (self.root / "cases.csv").write_text("case_id,gene,tissue\nA,G,Blood\nB,G,Liver\nC,G,Brain\nD,H,Lung\n")
        (self.analysis / "audit.csv").write_text(
            "trait_id,case_id,mode,status,detail\n"
            "cd,A,susie,completed,old pairing\n"
            "cd,B,susie,unassessed,old expression follow-up failed\n"
            "ad,D,susie,pending_ld,missing LD\n"
            "ad,D,abf,completed,sensitivity\n")

    def bf(self, trait, case, mode="susie", data=b"placeholder"):
        path = self.analysis / trait / case / mode / "gwas_bfs.rds"
        path.parent.mkdir(parents=True)
        path.write_bytes(data)
        return path.resolve()

    def test_fixed_choice_and_audit(self):
        (self.root / "regions.csv").write_text("case_id,start,end\nA,1,9\nC,1,1e+03\nB,2,1001\nD,1,500\n")
        self.bf("cd", "A")
        self.bf("cd", "C")
        widest = self.bf("cd", "B")
        self.bf("ad", "D", "abf")
        self.bf("ad", "A", data=b"")
        other = self.bf("cd", "D")
        for _ in range(2):
            self.assertEqual(build_index(self.analysis, self.out), 2)
        rows = list(read_csv(self.out / "gwas.csv"))
        self.assertEqual(rows, [dict(gene=g, trait="cd", format="em_susie", path=str(path),
                                     build="GRCh38") for g, path in (("G", widest), ("H", other))])
        audit = list(read_csv(self.out / "gwas_index_audit.csv"))
        self.assertCountEqual([row["decision"] for row in audit],
                              ["selected", "alternate", "alternate", "selected", "no_bf", "empty_file"])
        self.assertIn("pending_ld", [row["upstream_status"] for row in audit])

    def test_optional_metadata(self):
        (self.analysis / "audit.csv").unlink()
        self.bf("cd", "B")
        first = self.bf("cd", "A")
        self.assertEqual(build_index(self.analysis, self.out), 1)
        self.assertEqual(list(read_csv(self.out / "gwas.csv"))[0]["path"], str(first))

    def test_unavailable(self):
        with self.assertRaisesRegex(ValueError, "No nonempty"):
            build_index(self.analysis, self.out)
        self.assertEqual(len(list(read_csv(self.out / "gwas_index_audit.csv"))), 3)
        self.assertFalse((self.out / "gwas.csv").exists())

    def test_unknown_case(self):
        self.bf("cd", "E")
        with self.assertRaisesRegex(ValueError, "absent"):
            build_index(self.analysis, self.out)

    def test_preserve_existing_manifest(self):
        self.bf("cd", "A")
        self.out.mkdir()
        (self.out / "gwas.csv").write_text("existing\n")
        with self.assertRaises(FileExistsError):
            build_index(self.analysis, self.out)
        self.assertEqual((self.out / "gwas.csv").read_text(), "existing\n")
        self.assertFalse((self.out / "gwas_index_audit.csv").exists())


if __name__ == "__main__":
    unittest.main()
