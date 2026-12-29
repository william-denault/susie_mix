"""Path audit exercises. No cluster or large study files required."""
import csv
import hashlib
import io
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
from zipfile import ZipFile

sys.path.insert(0, str(Path(__file__).resolve().parent))
import references


class ReferenceTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.out = self.root / "inventory" / "test"
        self.mapping = {"results_em":"archive/em/mix/history", "output":"summary/output",
                        "simulation results":"simulation/main/n500",
                        "enrich_segdup":"script/enrichment/segdup_release",
                        "job/driver":"job/enrichment/driver",
                        "script/analysis/test.R":"script/draft/test.R"}

    def write(self, path, text):
        target = self.root / path
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(text,encoding="utf-8")
        return hashlib.sha256(target.read_bytes()).hexdigest()

    def review(self, *rows):
        target = self.root / "inventory/rcc/review.zip"
        target.parent.mkdir(parents=True, exist_ok=True)
        buf = io.StringIO()
        csv.writer(buf).writerows([["path","sha256","job"]] + list(rows))
        with ZipFile(str(target),"w") as z:
            z.writestr("scripts.csv",buf.getvalue())
            z.writestr("directories.csv","No inventory traversal needed.")

    def table(self, name):
        with (self.out / ("path_"+name+".csv")).open(encoding="utf-8",newline="") as f:
            return list(csv.DictReader(f))

    def test_inventory_and_new_releases(self):
        digest = self.write("job/driver",'#SBATCH --chdir=/project2/mstephens/wdenault/susie_mix\n'
                           'cd "$SLURM_SUBMIT_DIR"\nRscript ./script/analysis/test.R\n')
        self.write("experiments/run.R", 'x <- file.path(project, "results_em","priors.csv")\n')
        self.write("root.R", 'readRDS("simulation results/me.rds")\n'
                   'f <- "C:\\\\local\\\\susie_mix\\\\output\\\\a"\n'
                   'readRDS("/project2/mstephens/wdenault/susie_mix/simulation results/x")\n')
        self.write("enrich_segdup/run.R",'f <- normalizePath(getwd())\n'
                   'source("script/new.R")\nfit <- "DO_NOT_EMIT"\n')
        self.write("delta_mix_snp/new.R", "a <- 'results'\n")
        self.write("rcc_segdup/studies.sh",'bash "$root/enrich_segdup/run.sh"\n')
        self.write("job/logs/ignored.R", "unknown\n")
        self.write("results_em/never_read.R","never\n")
        self.write("script/binary.R", "\0")
        self.review(("experiments/run.R","old","0"),("job/driver",digest,"1"),("missing.R","","0"))
        result = references.audit(self.root,self.mapping,self.out)
        self.assertEqual((result["indexed"],result["scanned"],result["jobs"]),(3,6,1))
        self.assertEqual((result["changed"],result["missing"],result["skipped"]),(1,1,1))
        hits = self.table("references")
        self.assertEqual(sum(h["kind"]=="absolute" for h in hits),2)
        self.assertEqual(sum(h["kind"]=="project_root" for h in hits),1)
        self.assertEqual(sum(h["original"]=="simulation results" for h in hits),2)
        self.assertTrue(any(h["marker"]=="scheduler" and h["job"]=="1" for h in hits))
        self.assertTrue(any(h["marker"]=="variable" and h["original"]=="enrich_segdup" for h in hits))
        self.assertTrue(any(h["marker"]=="cwd" for h in hits))
        self.assertTrue(any(h["destination"]=="script/draft/test.R" for h in hits))
        self.assertNotIn("DO_NOT_EMIT",str(hits))
        self.assertEqual(self.root.joinpath("job/driver").read_text().count("#SBATCH"),1)
        with self.assertRaises(FileExistsError):
            references.audit(self.root,self.mapping,self.out)

    def test_matching_without_inventory(self):
        self.write("test.R","output <- data\nother <- '/tmp/output/x'\n"
                   "y <- 'results_em_stale/x'\nz <- 'output file'\n"
                   "s <- '/x/other_susie_mix/output'\nsource('script/analysis/test.R')\n")
        results = references.audit(self.root,self.mapping,self.out)
        self.assertEqual((results["indexed"],results["scanned"],results["relative"]),(0,1,1))
        self.assertEqual([h["original"] for h in self.table("references")],["script/analysis/test.R"])

    def test_moved_sources_only_count_once(self):
        new = self.mapping["enrich_segdup"]+"/run.R"
        digest = self.write(new,'x <- "output/x"\n')
        self.review(("enrich_segdup/run.R",digest,"0"))
        result = references.audit(self.root,self.mapping,self.out)
        self.assertEqual((result["scanned"],result["changed"],result["missing"]),(1,0,0))
        self.assertEqual(self.table("scripts")[0]["current"],new)

    def test_nested_static_calls_and_discovered_jobs(self):
        self.write("enrich_segdup/main.R",'#SBATCH --time=01:00:00\n'
                   'source(file.path(base,"script", "analysis", "test.R"))\n'
                   'x <- file.path("/project2/mstephens/wdenault/susie_mix","job","driver")\n')
        result = references.audit(self.root,self.mapping,self.out)
        self.assertEqual(result["jobs"],1)
        paths = {(r["kind"],r["destination"]) for r in self.table("references")}
        self.assertEqual(paths,{("relative","script/draft/test.R"),("absolute","job/enrichment/driver")})

    def test_reject_escape_and_never_read_data(self):
        self.review(("../oops.R","","0"))
        with self.assertRaises(ValueError):
            references.audit(self.root,self.mapping,self.out)
        self.write("results/case.rds","private data")
        self.review(("results/case.rds","","0"))
        self.assertEqual(references.audit(self.root,self.mapping,self.out)["skipped"],1)

    def test_existing_aliases_skipped(self):
        self.write("results_em/secret_job.R",'readRDS("output/b")\n')
        self.write("script/ignored/data.R",'x <- "output/x"')
        self.review(("script/ignored/data.R","","0"))
        # Emulate a directory junction on hosts where symlinks are unavailable.
        real = Path.lstat

        def alias(path):
            if path == self.root / "script/ignored":
                class Link:
                    st_file_attributes = 0x400
                    st_mode = 0
                return Link()
            return real(path)

        with patch.object(Path,"lstat",alias):
            counts = references.audit(self.root,self.mapping,self.out)
        self.assertEqual((counts["scanned"],counts["skipped"]),(0,1))


if __name__ == "__main__":
    unittest.main()
