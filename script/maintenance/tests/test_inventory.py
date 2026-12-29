"""Run using python3 -B script/maintenance/tests/test_inventory.py."""
import csv
import hashlib
import io
import json
import os
import stat
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import inventory


class InventoryTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve() / "susie_mix"
        self.root.mkdir()
        self.dest = self.root / "inventory/rcc"

    def put(self, name, text):
        file = self.root / name
        file.parent.mkdir(parents=True, exist_ok=True)
        file.write_bytes(text.encode())
        return file

    def scan(self, n=0):
        with redirect_stdout(io.StringIO()):
            self.report, errors = inventory.run(self.root, self.dest)
        self.assertEqual(errors,n)

    def rows(self, table):
        with (self.report / (table+".csv")).open(encoding="utf-8",newline="") as f:
            return list(csv.DictReader(f))

    def test_reports(self):
        code = 'library(data.table)\nsource("script/analysis.R")\nsusieR::susie(x,y)'
        file = self.put("α space.R", code)
        self.put("script/dup.R", code)
        self.put("job/launch", '#!/bin/bash\n#SBATCH --time=1\nRscript --vanilla "${project_dir}/script/analysis.R"')
        self.put("results_em/iteration_018/manifest.csv", "not-for-export")
        self.put("results_em/iteration_018/result.rds", "not-for-export")
        self.put(".git/config", "not-for-export")
        self.put(".Renviron", "not-for-export")
        self.put("password.py", "import NeverExpose")
        self.put("analysis.ipynb", json.dumps({"cells":[{"cell_type":"code",
                 "source":["import pandas"],"outputs":["import NeverExpose"]}]}))
        before = file.stat().st_mtime
        self.scan()
        scripts = {d["path"]: d for d in self.rows("scripts")}
        self.assertEqual(len(scripts),5)
        self.assertEqual(scripts["job/launch"]["job"],"1")
        self.assertEqual(scripts["α space.R"]["packages"],"data.table|susieR")
        self.assertEqual(scripts["analysis.ipynb"]["packages"],"pandas")
        self.assertEqual(scripts["α space.R"]["sha256"],hashlib.sha256(code.encode()).hexdigest())
        self.assertEqual(sum(bool(d["duplicate_of"]) for d in scripts.values()),1)
        self.assertEqual(scripts["password.py"]["sha256"],"")
        self.assertTrue(any(d["reference"]=="script/analysis.R" and d["script"]=="job/launch"
                            for d in self.rows("references")))
        self.assertEqual(len(self.rows("files")),8)
        folders = {d["path"]:d for d in self.rows("directories")}
        self.assertEqual(int(folders["."]["files"]),8)
        self.assertEqual(int(folders["results_em"]["files"]),2)
        self.assertIn("018", [d["iteration"] for d in self.rows("em_history")])
        self.assertIn("results_em/iteration_018/manifest.csv",[d["path"] for d in self.rows("markers")])
        self.assertEqual(file.stat().st_mtime,before)
        for item in self.report.iterdir():
            self.assertNotIn(b"NeverExpose",item.read_bytes())
            self.assertNotIn(b"not-for-export",item.read_bytes())
        self.scan()
        self.assertNotEqual(self.dest,self.report)
        self.assertTrue((self.dest/"README.md").exists())
        self.assertEqual(len(self.rows("files")),8)

    def test_refuses_root_and_reports_access_errors(self):
        with self.assertRaises(ValueError):
            inventory.run(self.root,self.root)
        self.put("script/file.R","x")
        with patch.object(inventory,"inspect_script",side_effect=PermissionError()):
            self.scan(1)
        self.assertEqual(self.rows("errors")[0]["path"],"script/file.R")

    def test_extensionless_legacy_jobs_and_archives(self):
        source = "#!/bin/bash\necho running"
        for path in ("experiments/em/controller_job", "output/worker_job", "recovery/gate_job",
                     "output/start", "experiments/start", "experiments/retry_scan"):
            self.put(path, source)
        self.put("job/scan_SHA256SUMS", "not a script")
        self.put("job/start.zip", "#SBATCH\nsource('never_unpack.R')")
        self.scan()
        jobs = {d["path"] for d in self.rows("scripts") if d["job"] == "1"}
        self.assertEqual(jobs, {"experiments/em/controller_job", "output/worker_job", "recovery/gate_job"})
        self.assertEqual(len(self.rows("scripts")), 6)
        self.assertEqual(len(self.rows("files")), 8)
        self.assertEqual(self.rows("references"), [])
        self.assertIn("job/scan_SHA256SUMS", [d["path"] for d in self.rows("markers")])

    def test_windows_reparse_point_and_posix_link_flags(self):
        self.assertTrue(inventory.is_link(SimpleNamespace(st_mode=stat.S_IFDIR, st_file_attributes=0x400)))
        self.assertTrue(inventory.is_link(SimpleNamespace(st_mode=stat.S_IFLNK)))
        self.assertFalse(inventory.is_link(SimpleNamespace(st_mode=stat.S_IFDIR)))

    def test_symlink(self):
        self.put("misc/one.rds","x")
        p = self.root / "link"
        try:
            os.symlink(str(self.root/"misc"),str(p),target_is_directory=True)
        except OSError:
            self.skipTest("Symlink creation unavailable")
        self.scan()
        self.assertEqual(len(self.rows("files")),1)
        self.assertEqual(self.rows("links")[0]["path"],"link")
        with self.assertRaises(ValueError):
            inventory.run(self.root,p/"report")


if __name__ == "__main__":
    unittest.main()
