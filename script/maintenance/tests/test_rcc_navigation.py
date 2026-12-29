"""Test with a small synthetic RCC tree. No access to real GTEx datasets."""
from contextlib import redirect_stdout
import csv
from io import StringIO
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from unittest import TestCase, main
from unittest.mock import patch
from zipfile import ZipFile
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import manage_rcc as rcc
import organize

def put(root, path, content="x"):
    out=root/path
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(content,encoding="utf-8")
    return out

def setup(root):
    put(root,"job/test")
    put(root,"results/G.rds")
    put(root,"results_em/iteration_018/results/G.rds")
    put(root,"results_em/iteration_018/completed/chunk_001.done")
    put(root,"results_em/iteration_017/results/G.rds")
    put(root,"script/analysis/slider_lead_direction_zeros.R")
    put(root,"slider_fit_npmle_unimod/current/npmle/iteration_001/results/gene_000001.rds")
    put(root,"job/slider_gwas.sh")
    put(root,"job/slurm-123.out")
    put(root,"simulation results/one.rds")
    put(root,"plot_slider.R")
    put(root,"enrich_mix18/run.sh")
    put(root,"delta_mix_snp/run.R")
    put(root,"experiments/slider_l1_initialization/run_susie_2026-11-19/code/driver.R")
    put(root,"small_delta_rcc/library/libs")
    put(root,rcc.ONLINE+"/iteration_summary.csv",
        "iteration,status,completed,genes,method,batches,updates_planned,updates_completed\n"
        "25,completed,TRUE,1,online,1,1,1\n26,running,FALSE,1,online,1,1,0\n")
    d=rcc.ONLINE+"/iteration_025/"
    put(root,d+"results/G.rds")
    put(root,d+"manifest.csv","gene\nG\n")
    batch=d+"batches/batch_01/"
    for name in rcc.REQUIRED+("commit.rds","receipts/G.json","success/G.csv"):
        put(root,batch+name,"gene\nG\n")
    (root/rcc.REVIEW).parent.mkdir(parents=True,exist_ok=True)
    with ZipFile(str(root/rcc.REVIEW),"x") as z:
        z.writestr("errors.csv","path,operation,reason\n")
        z.writestr("scripts.csv","path\njob/test\n")
        z.writestr("markers.csv","path\nresults_slide_prior_em/iteration_summary.csv\n")

class Check(TestCase):
    def test_review(self):
        with TemporaryDirectory() as temp,redirect_stdout(StringIO()):
            root=Path(temp).resolve()
            setup(root)
            d=rcc.ONLINE+"/iteration_025"
            self.assertEqual(rcc.check_online(root)[0],d)
            with patch.object(organize,"pinned",side_effect=AssertionError("unnecessary walk")):
                a=organize.execute(root,navigation=rcc.more_views)
            view={x[2]:x[1] for x in a if x[3]=="link"}
            self.assertIn("results/slider_em_last/iteration_025",view)
            self.assertEqual(view["simulation/main/n500"],"simulation results")
            self.assertFalse(any("slurm-123" in s for s in view))
            self.assertFalse(any(x[3]=="move" for x in a))
            self.assertFalse((root/"archive").exists())
            put(root,d+"/batches/batch_01/commit.rds","")
            self.assertIsNone(rcc.check_online(root)[0])
            with patch.object(sys,"argv",["manage.py","snapshot","--root",str(root)]):
                self.assertEqual(rcc.main(),0)
            with ZipFile(str(next((root/"archive/em").glob("*.zip")))) as z:
                self.assertIn("files/job/test",z.namelist())
                self.assertFalse(any("/results/G.rds" in name for name in z.namelist()))
                self.assertIn("files/results_em/iteration_018/completed/chunk_001.done",z.namelist())
                self.assertIsNone(z.testzip())

if __name__=="__main__":
    main()
