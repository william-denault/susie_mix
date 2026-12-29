"""Fixture-only tests. Run inside the unpacked release, without submitting jobs."""
import csv
import hashlib
import io
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
from zipfile import ZipFile
sys.path.insert(0,str(Path(__file__).resolve().parent))
import cleanup
import planning
import transaction as tx


class Migration(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.path = self.root/"inventory/physical/state.json"
        self.path.parent.mkdir(parents=True)
        self.state = dict(stack=[],preview=None,pending=None)
        for obj,attr in ((cleanup,"idle"),(cleanup,"checkpoint")):
            mock = patch.object(obj,attr,return_value={})
            mock.start()
            self.addCleanup(mock.stop)
        # Linux on RCC runs the real symlink operations. No Windows developer
        # permissions are required to exercise control flow on the laptop.
        if os.name=="nt":
            aliases = {}
            old_same = Path.samefile
            old_unlink = Path.unlink
            def stub(to,name):
                p=Path(name)
                with p.open("x") as f:
                    f.write(to)
                aliases[p]=to
            def unlink(p):
                aliases.pop(p,None)
                old_unlink(p)
            def same(p,q):
                return old_same(p.parent / aliases[p] if p in aliases else p,q)
            for obj,attr,method in (
                    (os,"symlink",stub),(os,"readlink",lambda p: aliases[Path(p)]),
                    (Path,"is_symlink",lambda p:p in aliases),
                    (Path,"samefile",same),(Path,"unlink",unlink)):
                item=patch.object(obj,attr,method)
                item.start()
                self.addCleanup(item.stop)
        self.files={
            "kernel_attempt.R":"a <- 4\n",
            "run_mixsqp_L1.R":"a <- 5\n",
            "plot_slider.R":"a <- 6\n",
            "generate_sim_figures.R":"dirname(normalizePath('--file='))\n",
            "plot_EM.R":"a <- 2\n",
            "script/scan_tissue_attempt/workhorse.R":"source('plot_slider.R')\n",
            "job/test1":"#SBATCH --job-name=example\ncd ./\n",
            "output/example/source.R":"x <- 'job/test1'\n"}
        text = io.StringIO()
        w = csv.writer(text)
        w.writerow(["path","sha256","job"])
        for name,body in self.files.items():
            self.create(name,body)
            h = hashlib.sha256(body.encode()).hexdigest()
            w.writerow([name,h if name!="plot_EM.R" else "changed","0"])
        (self.root/"inventory/rcc").mkdir()
        with ZipFile(str(self.root/"inventory/rcc/review.zip"),"w") as z:
            z.writestr("scripts.csv",text.getvalue())
        self.create("delta_uniform.zip","test")
        self.create("job/chunk_003.err","historical")
        self.create("results/G.rds","fixture")
        self.create("results_em/iteration_018/results/G.rds","unchanged")
        self.create("summary.unknown","mine")
        self.create("res_summary.RData","frozen")
        self.old_views={"script/draft/kernel_attempt.R":"kernel_attempt.R",
            "archive/em/mix/history":"results_em",
            "results/susie_mix/iteration_018":"results_em/iteration_018",
            "summary/analysis/example":"output/example"}
        rows = io.StringIO()
        w = csv.writer(rows)
        w.writerow(["action","source","target","sha256"])
        for name,src in self.old_views.items():
            p=self.root/name
            p.parent.mkdir(parents=True,exist_ok=True)
            os.symlink(os.path.relpath(str(self.root/src),str(p.parent)).replace("\\","/"),str(p))
            w.writerow(["link",src,name,""])
        self.create("inventory/layout_123/applied.csv",rows.getvalue())

    def create(self,name,body):
        p=self.root/name
        p.parent.mkdir(parents=True,exist_ok=True)
        p.write_bytes(body.encode())
        return p

    def plan(self,stage="clean",logs=False):
        cleanup.review(self.root,self.state,stage,logs)
        tx.write_json(self.path,self.state)
        return cleanup.load(self.root,self.state["preview"])[1]

    def apply(self):
        preview = self.state["preview"]
        cleanup.apply(self.root,self.state,self.path,preview["stage"],preview["id"])

    def restore(self,action="undo"):
        cleanup.restore(self.root,self.state,self.path,action)

    def test_clean_then_park_and_restore(self):
        m = cleanup.mapping(self.plan(logs=True))
        self.assertEqual(set(m),{"kernel_attempt.R","delta_uniform.zip","job/chunk_003.err"})
        self.apply()
        self.assertFalse((self.root/"kernel_attempt.R").exists())
        self.assertFalse((self.root/"script/draft/kernel_attempt.R").is_symlink())
        self.assertTrue((self.root/"plot_slider.R").is_file())
        self.assertTrue((self.root/"results_em").is_dir())
        self.plan("park")
        self.apply()
        self.assertTrue((self.root/"archive/em/mix/history").is_dir())
        self.assertFalse((self.root/"results_em").exists())
        self.assertEqual(tx.read_link(self.root/"results/susie_mix/iteration_018"),
                         "../../archive/em/mix/history/iteration_018")
        self.assertEqual(tx.read_link(self.root/"summary/analysis/example"),"../output/example")
        self.assertEqual((self.root/"results/G.rds").read_text(),"fixture")
        self.assertEqual((self.root/"summary.unknown").read_text(),"mine")
        self.restore("work")
        self.assertTrue((self.root/"results_em/iteration_018/results/G.rds").exists())
        self.assertFalse((self.root/"kernel_attempt.R").exists())
        self.restore()
        self.assertTrue((self.root/"job/chunk_003.err").is_file())
        for name,body in self.files.items():
            self.assertEqual((self.root/name).read_bytes(),body.encode())
        for name,src in self.old_views.items():
            self.assertTrue((self.root/name).samefile(self.root/src))

    def test_stale(self):
        self.plan()
        self.create("script/scan_tissue_attempt/workhorse.R","changed")
        with self.assertRaises(ValueError):
            self.apply()
        self.assertTrue((self.root/"kernel_attempt.R").exists())

    def test_incomplete_audit_keeps_scripts(self):
        (self.root/"job/test1").unlink()
        self.assertEqual(set(cleanup.mapping(self.plan())),{"delta_uniform.zip"})

    def test_deployment_checks_and_missing_warm_start(self):
        for folder in ("rcc_segdup","enrich_segdup"):
            script = folder+"/script.R"
            p=self.create(script,"print(1)")
            self.create(folder+"/SHA256SUMS",tx.digest(p)+"  "+script+"\n")
        for name in ("slider_fit_npmle_unimod/current/manifest.rds",
                     "slider_fit_npmle_unimod/current/SCAN_COMPLETE.rds",
                     "results_slide_prior_em/iteration_summary.csv",
                     "output/slider_small_delta/uniform_full/plan.rds",
                     "output/slider_small_delta/previous_full/plan.rds",
                     "small_delta_rcc/library/example",
                     "experiments/slider_l1_initialization/run_susie_2026-11-19/environment/r_library/example"):
            self.create(name,"fixture")
        self.create("results_em/iteration_018/manifest.csv","gene\nG\n")
        base="slider_fit_npmle_unimod/summaries/followup/enrichment/"
        current=base+"a"*32
        self.create(base+"latest_verified.txt",current+"\n")
        self.create(current+"/annotations.csv","example")
        with patch.object(planning,"MIX_GENES",1):
            with self.assertRaisesRegex(ValueError,"iteration_017"):
                planning.checkpoint(self.root,{})
            self.create("results_em/iteration_017/results/G.rds","fixture")
            before=planning.checkpoint(self.root,{})
            with patch.object(cleanup,"checkpoint",planning.checkpoint):
                remap=cleanup.mapping(self.plan("park"))
                self.apply()
                self.assertEqual(planning.checkpoint(self.root,remap),before)
                self.restore("work")
            self.assertEqual(planning.checkpoint(self.root,{}),before)
            self.create("enrich_segdup/script.R","altered")
            with self.assertRaisesRegex(ValueError,"Release hash mismatch"):
                planning.checkpoint(self.root,{})

    def test_missing_script_hash(self):
        review=self.root/"inventory/rcc/review.zip"
        with ZipFile(str(review),"r") as z:
            text=z.read("scripts.csv")
        old=hashlib.sha256(self.files["kernel_attempt.R"].encode()).hexdigest()
        with ZipFile(str(review),"w") as z:
            z.writestr("scripts.csv",text.replace(old.encode(),b""))
        self.assertEqual(set(cleanup.mapping(self.plan())),{"delta_uniform.zip"})

    def test_non_clobber(self):
        self.create("archive/bundles/delta_uniform.zip","other")
        with self.assertRaises(ValueError):
            self.plan()
        self.assertEqual((self.root/"archive/bundles/delta_uniform.zip").read_text(),"other")

    def test_reused_name(self):
        self.plan()
        self.apply()
        self.create("kernel_attempt.R","new file")
        with self.assertRaises(ValueError):
            self.restore()
        self.assertTrue((self.root/"archive/bundles/delta_uniform.zip").exists())
        self.assertEqual((self.root/"kernel_attempt.R").read_text(),"new file")

    def test_failure_between_moves(self):
        self.plan()
        before=tx.relocate
        def fail_once(src,dst,identity):
            if src.name=="kernel_attempt.R" and src.parent==self.root:
                raise OSError("Injected failure")
            before(src,dst,identity)
        with patch.object(tx,"relocate",fail_once):
            with self.assertRaises(OSError):
                self.apply()
        self.assertTrue((self.root/"delta_uniform.zip").exists())
        self.assertTrue((self.root/"script/draft/kernel_attempt.R").is_symlink())
        self.assertIsNone(tx.read_json(self.path)["pending"])

    def test_interrupted_file_move(self):
        p = self.plan()
        info = self.state["preview"]
        self.state.update(pending=info,preview=None)
        tx.write_json(self.path,self.state)
        for name,v in p["links"].items():
            tx.relink(self.root/name,v["before"],None)
        m=p["moves"][0]
        dst=tx.checked(self.root,m["dst"],True)
        os.link(str(self.root/m["src"]),str(dst))
        self.restore("recover")
        self.assertTrue((self.root/m["src"]).is_file())
        self.assertTrue((self.root/"script/draft/kernel_attempt.R").is_symlink())
        self.assertFalse((self.root/"archive/bundles/delta_uniform.zip").exists())

    def test_path_guards(self):
        for p in ("/etc/passwd","../a","a/../../b","a\\x","a//b","a/.git/foo"):
            with self.assertRaises(ValueError):
                tx.checked(self.root,p)
        with self.assertRaises(ValueError):
            tx.checked(self.root,"script/draft/kernel_attempt.R/surprise")

    def test_wrong_link(self):
        alias=self.root/"script/draft/kernel_attempt.R"
        alias.unlink()
        os.symlink("../../plot_EM.R",str(alias))
        with self.assertRaises(ValueError):
            self.plan()

    def test_pending_job(self):
        self.plan()
        with patch.object(cleanup,"idle",side_effect=ValueError("active job")):
            with self.assertRaises(ValueError):
                self.apply()
        self.assertTrue((self.root/"kernel_attempt.R").exists())

    def test_preflight_after_failure(self):
        self.plan()
        with patch.object(cleanup,"check_studies",side_effect=[None,ValueError("preflight")]):
            with self.assertRaises(ValueError):
                cleanup.apply(self.root,self.state,self.path,"clean",self.state["preview"]["id"],True)
        self.assertTrue((self.root/"delta_uniform.zip").exists())
        self.assertTrue((self.root/"script/draft/kernel_attempt.R").is_symlink())
        self.assertIsNone(tx.read_json(self.path)["pending"])


if __name__=="__main__":
    unittest.main()
