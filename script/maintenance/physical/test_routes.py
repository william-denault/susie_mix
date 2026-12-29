"""Check only in disposable folders, without requiring the GTEx data or Slurm."""
from pathlib import Path
import os
import stat
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
import routes


class TestRoutes(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()

    def touch(self, *names):
        for name in names:
            path = self.root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.touch()

    def test_root_and_mixed_simulation_names(self):
        self.touch("README.md", ".Rhistory", "susie_mix.Rproj", "results/ABC.rds",
                   "plot_slider.R", "slider_em result_plot.R", "unrelated.R",
                   "my.zip", "rcc_cleanup.zip", "simulation results/rep1.rds",
                   "enrich_segdup/run.sh", "job/README.md")
        expected = {
            "plot_slider.R": "script/plot/legacy/rcc/plot_slider.R",
            "slider_em result_plot.R": "script/plot/legacy/rcc/slider_em result_plot.R",
            "rcc_cleanup.zip": "archive/bundles/rcc_cleanup.zip",
            "simulation results": "simulation/main/n500",
            "enrich_segdup": "script/enrichment/segdup_release"
        }
        self.assertEqual(routes.routes(self.root), expected)
        self.touch("simulation_results/rep1.rds")
        expected["simulation results"] = "simulation/main/rcc_flat"
        expected["simulation_results"] = "simulation/main/n500"
        self.assertEqual(routes.routes(self.root), expected)
        self.assertFalse((self.root / "simulation").exists())

    def test_job_and_script_coverage(self):
        self.touch("job/slide_parallel_control_123.out", "job/slider_summary_001_123.err",
                   "job/other.out", "job/slide_parallel_control_notes.err",
                   "job/em_susie_mix", "script/analysis/em_analysis_utils.R",
                   "job/README.md", "job/logs/testmix.out")
        self.assertEqual(routes.job_log_routes(self.root), {
            "job/slide_parallel_control_123.out": "archive/logs/slider_em/slide_parallel_control_123.out",
            "job/slider_summary_001_123.err": "archive/logs/slider_em/slider_summary_001_123.err",
        })
        self.assertEqual(routes.script_routes(self.root), {
            "job/em_susie_mix": "job/scan/susie_mix/em_susie_mix",
            "script/analysis/em_analysis_utils.R": "script/analysis/susie_mix/em_analysis_utils.R",
        })

    def test_no_link_traversal(self):
        self.touch("elsewhere/job/slide_parallel_control_123.out", "elsewhere/job/em_susie_mix")
        def verify():
            self.assertEqual(routes.routes(self.root), {})
            self.assertEqual(routes.script_routes(self.root), {})
            self.assertEqual(routes.job_log_routes(self.root), {})
        if os.name == "nt":
            # Local check without elevated symlink privileges.
            self.touch("job/em_susie_mix", "job/slide_parallel_control_123.out", "results_em/file")
            original = Path.lstat
            def junction(p):
                if p in (self.root / "results_em", self.root / "job"):
                    return SimpleNamespace(st_mode=stat.S_IFDIR, st_file_attributes=0x400)
                return original(p)
            with patch.object(Path, "lstat", junction):
                verify()
        else:
            (self.root / "job").symlink_to("elsewhere/job", target_is_directory=True)
            (self.root / "results_em").symlink_to("elsewhere", target_is_directory=True)
            verify()

    def test_distinct_source_and_destination_trees(self):
        for d in routes.DIRECTORIES:
            (self.root / d).mkdir()
        for base, groups in (("", routes.ROOT_FILES), ("script/analysis", routes.ANALYSIS_FILES),
                             ("job", routes.JOB_FILES)):
            for names in groups.values():
                self.touch(*(Path(base) / name for name in names))
        all_moves = routes.routes(self.root)
        all_moves.update(routes.script_routes(self.root))
        targets = set(all_moves.values())
        self.assertEqual(len(all_moves), len(targets))
        paths = targets.union(all_moves)
        self.assertEqual(len(paths), 2 * len(all_moves))
        for path in paths:
            self.assertFalse(Path(path).is_absolute())
            self.assertNotIn("..", Path(path).parts)
            self.assertFalse(paths.intersection(p.as_posix() for p in Path(path).parents))


if __name__ == "__main__":
    unittest.main()
