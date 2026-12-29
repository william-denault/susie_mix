"""Test the RCC snapshot in isolated fixtures. Run with python3 -B."""
import io
import os
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
from zipfile import ZipFile

import check_progress as monitor


def put(path, content="saved"):
    path.parent.mkdir(exist_ok=True, parents=True)
    path.write_text(content)


class Progress(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.addCleanup(os.chdir, os.getcwd())
        os.chdir(tmp.name)
        self.sim = monitor.SIM
        self.sim.mkdir(parents=True)
        self.enr = monitor.BASE / "mix18_segdup" / monitor.KEY
        self.follow = monitor.BASE / "mix18_followup" / monitor.KEY
        self.run_id = "20261222T150000_99"
        self.folder = self.follow / self.run_id
        self.accounting = []
        self.live = []

    def snapshot(self, *args):
        def fake(argv):
            self.assertIn(argv[0], ("sacct", "squeue"))
            return self.accounting if argv[0] == "sacct" else self.live
        before = {p: p.stat().st_mtime_ns for p in Path(".").rglob("*")}
        capture = io.StringIO()
        with patch.object(monitor, "slurm", fake), patch("sys.argv", ["check"]+list(args)):
            with redirect_stdout(capture):
                monitor.main()
        self.assertEqual(before, {p: p.stat().st_mtime_ns for p in Path(".").rglob("*")})
        return capture.getvalue()

    def test_partial_and_failed(self):
        put(self.sim/"rep_0001/complete.rds")
        put(self.sim/"rep_0001/block_001.rds")
        put(self.sim/"rep_0002/block_001.rds")
        put(self.sim/"rep_0002/block_002.rds", "")
        put(self.sim/"worker_65717570_4.log", "Example worker error")
        self.accounting = ["65717570_1|COMPLETED|0:0", "65717570_1.batch|COMPLETED|0:0",
                           "65717570_2|PENDING|0:0", "65717570_4|TIMEOUT|0:1",
                           "65717570_[5-400%16]|PENDING|0:0"]
        self.live = ["65717570|2|RUNNING|node", "65717570|3|PENDING|(JobArrayTaskLimit)",
                     "65717573|N/A|PENDING|(Dependency)", "123|1|RUNNING|node"]
        out = self.snapshot()
        self.assertIn("145 / 56,000", out)
        self.assertIn("1 RUNNING", out)
        self.assertIn("Example worker error", out)
        self.assertIn("start 65717573", out)
        self.assertNotIn("2 COMPLETED", out)

    def test_completed_and_resumed(self):
        put(self.enr/"review.zip","still writing")
        self.accounting = ["65717573|COMPLETED|0:0"]
        self.assertNotIn("run.sh start", self.snapshot())
        with ZipFile(str(self.enr/"review.zip"),"w") as z:
            for name in ("cs_counts.csv", "all/cs_scores.csv", "no_segdup/cs_scores.csv"):
                z.writestr(name, "x")
        self.assertIn("run.sh start\n", self.snapshot())
        put(self.follow/"latest.txt",self.run_id)
        put(self.folder/"jobs.tsv","prepare\t111\nworker\t112\nworker\t113\npack\t114\n")
        put(self.folder/"cache/worker_001.rds")
        put(self.folder/"cache/worker_033.rds")
        with ZipFile(str(self.folder/"review.zip"),"w") as z:
            for name in ("coloc/coloc_pairs.csv", "cs/cs_estimates.csv", "recurrence/member_enrichment.csv"):
                z.writestr("tables/"+name, "x")
        out = self.snapshot("--logs")
        self.assertIn("113  follow worker",out)
        self.assertNotIn("112  follow worker",out)
        self.assertIn("1 / 32",out)
        self.assertIn("Follow-up ZIP  index OK",out)
        self.assertNotIn("run.sh start",out)

    def test_missing_slurm(self):
        with patch.object(monitor.subprocess,"run",side_effect=FileNotFoundError("missing")), \
                patch("sys.argv", ["check"]), redirect_stdout(io.StringIO()) as buf:
            monitor.main()
        self.assertIn("sacct unavailable",buf.getvalue())
        self.assertIn("squeue unavailable",buf.getvalue())
        self.assertIn("no Slurm record",buf.getvalue())

    def test_recovery(self):
        key = "b"*32
        put(self.enr.parent/"recovery_key.txt",key)
        put(self.enr.parent/key/"recovery_jobs.tsv","audit\t980\nworker\t981\nreport\t982\n")
        put(Path("summary/susie_mix/iteration_018_snp")/key/"recovery_ready.rds")
        self.accounting = ["980|COMPLETED|0:0","981_1|RUNNING|0:0"]
        out = self.snapshot()
        self.assertIn("980  eligibility audit",out)
        self.assertIn("981  GTEx enrichment",out)
        self.assertIn("982  enrichment report",out)
        self.assertIn("Checkpoint audit verified",out)
        self.assertNotIn("65717572",out)
        self.assertNotIn("run.sh start",out)
        self.assertIn("65717572", self.snapshot("--key",monitor.KEY))


if __name__ == "__main__":
    unittest.main()
