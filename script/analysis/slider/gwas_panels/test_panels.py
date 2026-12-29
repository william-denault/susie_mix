"""Offline tests, run python3 -B script/analysis/slider/gwas_panels/test_panels.py."""
import base64
import csv
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import tempfile
import unittest
from email.message import Message
from unittest.mock import patch
import panels as p
import transfer


def bgz(path, lines):
    with gzip.open(path, "wt", encoding="utf-8") as dst:
        for line in lines:
            dst.write("\t".join(map(str, line))+"\n")
    return path


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


class TestPanels(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.root = self.work / "data"
        self.manifest = self.work / "finngen_R13_manifest.tsv"
        self.url = p.FG + "finngen_R13_I9_CHD.gz"
        self.manifest.write_text("phenocode\tphenotype\tcategory\tnum_cases\tnum_controls\tpath_bucket\tpath_https\n"
                                 f"I9_CHD\tCHD\tIX\t25\t75\tNA\t{self.url}\n"
                                 f"QT\tQuantitative\tV\t100\t0\tNA\t{p.FG}finngen_R13_QT.gz\n")
        self.fg = list(p.finn_catalog(self.manifest))[0]
        self.catalog = p.catalog("panukb")
        self.chain = self.work / "hg19ToHg38.over.chain.gz"
        with gzip.open(self.chain, "wt") as f:
            for c in range(1, 23):
                sign = "-" if c == 2 else "+"
                f.write(f"chain 1 chr{c} 100 + 0 100 chr{c} 100 {sign} 0 100 {c}\n100\n\n")
        self.chain_pin = {**p.CHAIN, "md5":p.stats.digests(self.chain)["md5"]}

    def test_pinned_catalog(self):
        self.assertEqual(len(self.catalog), 207)
        self.assertEqual(sum(r["bytes"] for r in self.catalog.values()), 468619491012)
        self.assertEqual(self.catalog["panukb_biomarkers_30600"]["n_fallback"], 367192)
        self.assertAlmostEqual(self.catalog["panukb_icd10_e11"]["n_fallback"],
                               4 * 22634 * 397897 / (22634+397897))
        regional = self.work / "panukb_207.tsv"
        upstream = p.HERE / "phenotype_manifest.tsv.bgz"
        if upstream.is_file():
            import build_panukb
            build_panukb.extract(upstream, regional)
            self.assertEqual(hashlib.sha256(regional.read_bytes()).hexdigest(), p.PAN_HASH)

    def test_manifest_is_local_and_requires_canonical_public_urls(self):
        self.assertEqual([s["trait_id"] for s in p.finn_catalog(self.manifest)], ["finngen_i9_chd"])
        with self.assertRaisesRegex(ValueError, "FINNGEN_MANIFEST"):
            list(p.finn_catalog(None))
        content = self.manifest.read_text()
        self.manifest.write_text(content.replace(self.url, self.url+"?token=HIDDEN"))
        with self.assertRaises(ValueError) as err:
            list(p.finn_catalog(self.manifest))
        self.assertNotIn("HIDDEN", str(err.exception))
        self.manifest.write_text(content+content.splitlines()[1]+"\n")
        with patch.dict(os.environ, {"FINNGEN_MANIFEST":str(self.manifest)}):
            with self.assertRaisesRegex(ValueError,"Duplicate"):
                p.catalog("finngen")

    def test_finngen_end_to_end_and_frozen_reuse(self):
        original = bgz(self.work/"fg.gz",
                       [["#chrom","pos","ref","alt","rsids","nearest_genes","pval","mlogp","beta",
                         "sebeta","af_alt","af_alt_cases","af_alt_controls"]] +
                       [[c,71,"C","T","rs1","G",.02,1.70,-.8,.35,.7,.4,.8] for c in range(1,23)])
        stored = p.prepare(self.root, self.fg, original, download_only=True)
        self.assertEqual(stored.parent.name, "finngen_i9_chd")
        self.assertFalse((self.root/"derived").exists())
        dest = p.prepare(self.root, self.fg)
        row, = table(dest/"chr2.tsv")
        self.assertEqual(list(row), p.stats.io_gwas.FIELDS)
        self.assertEqual((row["position"], row["effect_allele"], row["other_allele"]), ("71","T","C"))
        self.assertEqual([float(row[k]) for k in ["beta","se","eaf","n","p"]],[-.8,.35,.7,75,.02])
        self.assertEqual(dest,p.prepare(self.root,self.fg))
        with self.assertRaisesRegex(ValueError,"Different source"):
            p.prepare(self.root, {**self.fg,"n_cases":45})
        (dest/"chr8.tsv").write_text("changed")
        with self.assertRaisesRegex(ValueError,"Edited chromosome"):
            p.prepare(self.root,self.fg)
        stored.write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError,"receipt"):
            p.prepare(self.root,self.fg)

    def test_pan_quantitative_and_binary(self):
        for key in ("panukb_biomarkers_30600", "panukb_icd10_e11"):
            entry = self.catalog[key]
            case = bool(entry["n_controls"])
            freq = ["af_cases_EUR","af_controls_EUR"] if case else ["af_EUR"]
            header = ["chr","pos","ref","alt","beta_meta","low_confidence_EUR","beta_EUR",
                      "se_EUR","neglog10_pval_EUR"] + freq
            lines = [[c,10,"C","T",8.0,flag,.3,.001,3.0] + ([.6,.2] if case else [.2])
                     for c in range(1,23) for flag in ["false","true","NA"]]
            raw = bgz(self.work / (key+".bgz"), [header] + lines)
            src = dict(entry, **p.stats.digests(raw))
            with patch.object(p,"CHAIN",self.chain_pin):
                out = p.prepare(self.root,src,raw,self.chain)
                self.assertEqual(out, p.prepare(self.root,src))
            meta = json.loads((out/"metadata.json").read_text())
            self.assertEqual(meta["counts"]["not_high_confidence_EUR"],44)
            self.assertEqual(meta["counts"]["reverse_strand"],1)
            self.assertEqual(meta["rows_by_chr"], {str(c):1 for c in range(1,23)})
            row, = table(out/"chr2.tsv")
            self.assertEqual((row["position"],row["effect_allele"],row["other_allele"]),("91","A","G"))
            self.assertEqual(float(row["beta"]), .3)
            self.assertEqual(float(row["p"]), .001)
            self.assertAlmostEqual(float(row["eaf"]), (.6*22634+.2*397897)/(22634+397897) if case else .2)
            self.assertAlmostEqual(float(row["n"]), entry["n_fallback"])
            self.assertEqual((out/"READY").read_text().strip(),p.stats.io_gwas.checksum(out/"metadata.json"))

    def test_reject_bad_pan_schema_and_incomplete_input(self):
        raw = bgz(self.work/"pan.bgz",[["chr","pos","ref","alt","beta_meta"]])
        src = dict(self.catalog["panukb_biomarkers_30600"], **p.stats.digests(raw))
        with patch.object(p,"CHAIN",self.chain_pin), self.assertRaisesRegex(ValueError,"ancestry-specific"):
            p.prepare(self.root,src,raw,self.chain)
        self.assertFalse((self.root/"derived/gwas"/src["trait_id"]).exists())
        raw = bgz(self.work/"fg.gz",[list(p.FINN_COLUMNS.values()),[1,19,"G","A",.8,.35,.3,.2]])
        with self.assertRaisesRegex(ValueError,"22 autosomes"):
            p.prepare(self.root,self.fg,raw)
        self.assertFalse((self.root/"derived/gwas"/self.fg["trait_id"]).exists())

    def test_range_validation_and_recovery(self):
        b = b"actual release"
        md5 = hashlib.md5(b).hexdigest()
        s = dict(self.catalog["panukb_biomarkers_30600"],md5=md5,bytes=len(b))
        dest = self.work / "raw"
        part = self.work / (".raw."+md5+".part")
        part.write_bytes(b[:3])
        def block(url,start,end,total):
            return b[start:end+1]
        with patch.object(transfer,"get_block",side_effect=block) as get:
            transfer.stage_bytes(s,dest,None,p.stats.digests)
            self.assertEqual(get.call_args.args[1],3)
            self.assertEqual(dest.read_bytes(),b)
            with self.assertRaises(FileExistsError):
                transfer.stage_bytes(s,dest,None,p.stats.digests)
        with patch.object(transfer,"get_block",return_value=b"corrupt"),self.assertRaises(ValueError):
            transfer.stage_bytes(s,self.work/"bad",None,p.stats.digests)
        self.assertFalse((self.work/"bad").exists())
        stream = io.BytesIO(b)
        stream.headers = {"Content-Range":"bytes 1-4/5"}
        stream.status = 206
        stream.geturl=lambda: s["url"]
        with patch.object(transfer,"request",return_value=stream),self.assertRaises(OSError):
            transfer.get_block(s["url"],0,len(b)-1,len(b))

    def test_google_digest_and_header(self):
        b = b"FinnGen example"
        md5 = hashlib.md5(b).digest()
        def reply():
            stream = io.BytesIO(b"")
            stream.status = 200
            stream.geturl = lambda: self.url
            stream.headers = Message()
            stream.headers["Content-Length"] = str(len(b))
            stream.headers["x-goog-hash"] = "crc32c=asbg, md5=" + base64.b64encode(md5).decode()
            return stream
        with patch.object(transfer, "request", return_value=reply()):
            self.assertEqual(transfer.google_release(self.fg), (len(b), md5.hex()))
        with patch.object(transfer, "request", return_value=reply()), self.assertRaises(ValueError):
            transfer.stage_bytes(dict(self.fg,md5="a"*32), self.work/"no", None, p.stats.digests)
        with self.assertRaises(ValueError):
            transfer.request(self.url+"?secret", "HEAD", {})


if __name__ == "__main__":
    unittest.main()
