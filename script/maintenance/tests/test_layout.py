"""Exercise a disposable project without touching local jobs or scans."""
import csv
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from unittest import TestCase, main
from unittest.mock import patch
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import organize
import layout
import rcc

class TestLayout(TestCase):
    def test_inventory_and_round(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            (root/"results_em").mkdir()
            (root/"results").mkdir()
            (root/"results/ABC.rds").write_bytes(b"dummy")
            (root/layout.ONLINE).mkdir()
            (root/layout.ONLINE/"iteration_summary.csv").write_text(
                "iteration,status,completed\n1,completed,TRUE\n2,running,FALSE\n")
            self.assertEqual(layout.last_completed(root),layout.ONLINE+"/iteration_001")
            self.assertEqual(rcc.audit(root),0)
            self.assertTrue((root/"inventory/rcc/review.zip").is_file())
            self.assertFalse((root/"archive").exists())
            self.assertFalse((root/"results/susie_mix").exists())
            with (root/"inventory/rcc/layout/baseline.csv").open() as f:
                self.assertEqual(list(csv.DictReader(f))[0]["gene"],"ABC")
            with self.assertRaises(ValueError):
                organize.safe(root,"../outside")

    def test_verified_move_and_replay(self):
        # Keep this test independent of OS privileges for junction creation.
        with TemporaryDirectory() as tmp, patch.object(organize,"paths",return_value={}):
            root=Path(tmp).resolve()
            (root/"script/analysis").mkdir(parents=True)
            f=root/"example.R"
            f.write_bytes(b"sample")
            manifest=root/"moves.csv"
            manifest.write_text("source,target,sha256\nexample.R,script/draft/example.R,"+
                                organize.sha(f)+"\n")
            with patch.object(organize,"__file__",str(root/"organize.py")):
                organize.execute(root,move=True)
                self.assertTrue(f.exists())
                organize.execute(root,apply=True,move=True)
                self.assertFalse(f.exists())
                actions=organize.execute(root,apply=True,move=True)
                self.assertTrue(all(x[3]=="already" for x in actions))
                organize.execute(root,apply=True,restore=True)
                self.assertEqual(f.read_bytes(),b"sample")
                f.write_bytes(b"changed")
                self.assertEqual(organize.execute(root,move=True)[0][3],"different")
                g=root/"script/draft/example.R"
                g.write_bytes(b"keep")
                with self.assertRaises(ValueError):
                    organize.execute(root,apply=True,move=True)
                self.assertEqual(g.read_bytes(),b"keep")
                self.assertEqual(f.read_bytes(),b"changed")

if __name__=="__main__":
    main()
