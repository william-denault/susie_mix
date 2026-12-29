"""Offline checks. Run from the project root after extracting the GWAS ZIP."""
import hashlib
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from zipfile import ZipFile
import workflow as w
import core_stats as c


class TestWorkflow(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.folder = self.root/"run"
        self.wave = self.folder/"waves"/"test"
        env = patch.dict(w.ENV, w.SETTINGS)
        env.start()
        self.addCleanup(env.stop)
        w.ENV.pop("GWAS_TRAITS", None)

    def test_selection(self):
        ids=w.selection("core47")[0]
        self.assertEqual(len(ids),47)
        with (w.APP/"core47.tsv").open(encoding="utf8",newline="") as source:
            self.assertEqual(ids,[r["trait_id"] for r in w.csv.DictReader(source,delimiter="\t")])
        self.assertEqual(len(w.selection("panukb")[0]), 6)
        w.ENV["GWAS_TRAITS"]="all"
        self.assertEqual(len(w.selection("panukb")[0]), 207)
        w.ENV["GWAS_TRAITS"]="ad,ad"
        with self.assertRaises(ValueError):
            w.selection("core47")

    def test_finn_selection(self):
        manifest = self.root/"example.tsv"
        codes = ["I9_CHD","G6_ALZHEIMER","T2D","M13_RHEUMA"]
        w.table(manifest,"phenocode phenotype num_cases num_controls path_https",[
            (k,"example",100,1000,"https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_"+k+".gz")
            for k in codes])
        w.ENV["FINNGEN_MANIFEST"]=str(manifest)
        self.assertEqual(w.selection("finngen")[0],["finngen_"+k.lower() for k in codes])

    def test_waves(self):
        answers = ["verified\n%d;midway" % i for i in range(100,109)]
        with patch.object(w,"run",side_effect=answers) as submit:
            w.queue_wave(self.folder,["a","b","c","d","e"])
        self.assertEqual([j[1] for j in w.jobs(self.folder)],[
            "prepare","ld","stats","fit","collect","extract","summarize","verify","advance"])
        self.assertIn("--array=1-88%6",submit.call_args_list[3].args)
        self.assertIn("--dependency=afterok:101,afterany:102",submit.call_args_list[3].args)
        self.assertEqual(w.read(next((self.folder/"waves").glob("*/wave.json")))["next"],["e"])
        with patch.object(w,"run",return_value="109"):
            w.queue_wave(self.folder,[])
        self.assertEqual(w.jobs(self.folder)[-1][1],"report")

    def test_collect_and_continue(self):
        for t in ["a","c","d"]:
            w.save(self.wave/("stats_"+t),{})
        for t in ["a","d"]:
            w.save(self.wave/f"fit_{t}_1_1",{})
        def collect(root,folder,t,phase):
            dest=folder/"traits"/t
            if t=="a":
                w.table(dest/"gwas.csv","gene trait format path build",
                        [["GENE1","a","susie_rss","x.rds","GRCh38"]],",")
            else:
                w.save(dest/"zero_components.json",{})
            return dest
        with patch.object(w,"pipeline",side_effect=collect), patch.object(w,"monitor_ld"), patch.object(w,"R") as r:
            w.collect(self.folder,self.wave,list("abcd"),self.root,["1"],1)
        r.assert_called_once_with(w.ENGINE/"followup.R","coloc","prepare")
        self.assertEqual(w.read(self.wave/"problems.json"),{"b":"stats","c":"fit"})
        self.assertEqual(w.read(self.wave/"batch.json")["accepted"],["a"])
        self.assertFalse(w.complete(self.folder,"a"))
        self.assertEqual(w.read(self.folder/"done/d.json")["state"],"zero_gwas_components")
        w.save(self.wave/"wave.json",{"traits":list("abcd"),"next":["e"]})
        spec={"panel":"core47","root":str(self.root)}
        with patch.object(w,"queue_wave") as submit, patch.object(w,"verified_spec",return_value=spec):
            w.worker(self.folder,self.wave,"advance")
        submit.assert_called_once_with(self.folder,["e"])

    def test_partial_archive(self):
        with patch.object(w,"APP",w.APP.resolve()):
            old=Path.cwd()
            try:
                w.os.chdir(self.root)
                w.save(self.folder/"done/ad.json",dict(state="zero_gwas_components",wave="abc"))
                spec=dict(panel="core47",traits=["ad","crohn"],settings=w.SETTINGS)
                with self.assertRaisesRegex(ValueError,"Partial report"):
                    w.report(self.folder,self.wave,spec)
                record=w.read(self.folder/"latest_report.json")
                self.assertEqual(record["verified_coloc"],0)
                with ZipFile(record["archive"]) as z:
                    self.assertIn(b"crohn\tincomplete",z.read("status.tsv"))
            finally:
                w.os.chdir(old)

    def test_ebi_resume(self):
        data=b"abc123"
        md5=hashlib.md5(data).hexdigest()
        (self.root/f".data.{md5}.partial").write_bytes(data[:2])
        out=self.root/"stage"/"data"
        out.parent.mkdir()
        src=dict(url="https://ftp.ebi.ac.uk/fixture",md5=md5,trait_id="test")
        with patch.object(c,"block",side_effect=[(b"a",6),(data[2:],6)]) as block:
            c.ranged(src,out)
        self.assertEqual(out.read_bytes(),data)
        self.assertEqual(block.call_args.args[1],2)

    def test_empty_comparisons(self):
        w.table(self.root/"all_reported/coloc_audit.csv","trait method status n",
                [["a","npmle","ok",1],["b","npmle","low_eqtl_mass",3],["b","unimodal","ok",2]],",")
        w.receipts(self.folder,self.wave,self.root,["a","b","c"])
        states = w.destinations(self.folder,dict(traits=["a","b","c"]))
        self.assertEqual([d["state"] for d in states.values()],
                         ["verified","no_assessable_pairs","no_assessable_pairs"])


if __name__=="__main__":
    unittest.main()
