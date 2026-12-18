"""Offline tests with a simulated EBI server and the production GWAS harmonizer."""
import gzip
import hashlib
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import recover as r


class Reply(io.BytesIO):
    def __init__(self, request, data, mode):
        self.url = request.full_url
        first, last = map(int, request.get_header("Range").split("=")[1].split("-"))
        self.status = 200 if mode == "full" else 206
        self.headers = {"Content-Range": f"bytes {first}-{last}/{len(data)}"}
        content = data[first:last+1]
        if mode == "short":
            content = content[:-1]
        elif mode == "corrupt":
            content = bytes([content[0] ^ 1]) + content[1:]
        elif mode == "offset":
            self.headers["Content-Range"] = "bytes 100-200/900"
        elif mode == "http":
            self.url = "http://example.org/redirect"
        super().__init__(content)

    def geturl(self):
        return self.url


class TestRecovery(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        src = r.stats.registry()["platelet_count"].copy()
        columns = src["columns"]
        text = ["\t".join(columns.values())]
        for i in range(1, 23):
            values = dict(chromosome=str(i), position=str(i*1000), effect_allele="A", other_allele="G",
                          beta=".02", se=".01", eaf=".24", p=".04")
            text.append("\t".join(values[k] for k in columns))
        data = gzip.compress(("\n".join(text) + "\n").encode(), mtime=0)
        src["md5"] = hashlib.md5(data).hexdigest()
        self.source = src
        self.data = data
        self.pin = dict(trait=src["trait_id"], md5=src["md5"], metadata_md5=src["md5"],
                        sha256=hashlib.sha256(data).hexdigest(), bytes=len(data), block_size=44,
                        blocks=[hashlib.sha256(data[i:i+44]).hexdigest() for i in range(0,len(data),44)],
                        url=src["url"], checked_on="2026-12-18")
        self.path = self.root / "sample.tsv.gz"
        self.requests = []
        self.outcomes = []
        self.mock = patch.object(r, "urlopen", side_effect=self.respond)
        self.mock.start()
        self.addCleanup(self.mock.stop)
        sleep = patch.object(r.time, "sleep")
        sleep.start()
        self.addCleanup(sleep.stop)

    def respond(self, req, timeout):
        self.requests.append(req.get_header("Range"))
        mode = self.outcomes.pop(0) if self.outcomes else "ok"
        if mode == "interrupt":
            raise KeyboardInterrupt
        return Reply(req, self.data, mode)

    def test_ranges_and_resume(self):
        self.outcomes = ["ok", "ok", "interrupt"]
        with self.assertRaises(KeyboardInterrupt):
            r.resume(self.path, self.pin)
        self.assertFalse(self.path.exists())
        partial = next(self.root.glob("*.part"))
        with partial.open("r+b") as f:
            f.seek(45)
            f.write(b"bad")
        self.requests.clear()
        r.resume(self.path, self.pin)
        self.assertNotIn("bytes=0-43", self.requests)
        self.assertEqual(self.requests[0], "bytes=44-87")
        self.assertEqual(self.path.read_bytes(), self.data)
        self.assertFalse(partial.exists())

    def test_retry_only_damaged_range(self):
        self.outcomes = ["ok","short","offset","corrupt","http","full","ok"]
        r.resume(self.path, self.pin)
        self.assertEqual(self.requests[0], "bytes=0-43")
        self.assertEqual(self.requests[1:7], ["bytes=44-87"] * 6)
        self.assertEqual(self.path.read_bytes(), self.data)

    def test_never_publish_invalid(self):
        self.outcomes = ["corrupt"] * 8
        with self.assertRaises(ValueError):
            r.resume(self.path, self.pin)
        self.assertFalse(self.path.exists())
        with self.assertRaisesRegex(ValueError, "Expected md5"):
            r.resume(self.path, dict(self.pin, md5="a"*32))
        self.assertFalse(self.path.exists())

    def test_registry_stays_pinned(self):
        self.assertEqual(r.source_for(self.source, self.pin), self.source)
        for fields in [dict(url="https://example.org/a"), dict(metadata_md5="bad"),
                       dict(md5="wrong"), dict(trait="different")]:
            with self.assertRaises(ValueError):
                r.source_for(self.source, dict(self.pin, **fields))

    def test_import_and_reuse(self):
        manifest = self.root / "releases.json"
        manifest.write_text(json.dumps(self.pin))
        with patch.object(r, "HERE", self.root):
            path = r.stage(self.root, self.source, self.pin)
            dest = r.stats.prepare(self.root, self.source)
            self.assertTrue((dest / "READY").is_file())
            self.assertEqual(len(list(dest.glob("chr*.tsv"))), 22)
            self.requests.clear()
            self.assertEqual(r.stage(self.root, self.source, self.pin), path)
            self.assertEqual(r.stats.prepare(self.root, self.source), dest)
            self.assertEqual(self.requests, [])
            path.write_bytes(b"corrupt")
            with self.assertRaisesRegex(ValueError, "Refusing"):
                r.stage(self.root, self.source, self.pin)
            self.assertEqual(path.read_bytes(), b"corrupt")
            self.assertEqual(self.requests, [])

    def test_cached_tasks_and_missing_marker(self):
        for name in ["raw/gwas/crohn/trait.gz.json", "derived/gwas/crohn/READY"] + [
                "derived/ld/chr%d.READY" % i for i in range(1, 23)]:
            path = self.root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.touch()
        with patch.object(r.stats, "registry", return_value={"crohn": {"url": "https://example.org/trait.gz"}}), \
                patch.object(r.stats, "prepare") as stats, patch.object(r.ld, "prepare") as ld:
            r.cache(self.root)
            stats.assert_called_once()
            self.assertEqual([c.args[1] for c in ld.call_args_list], list(range(1, 23)))
            self.assertTrue(all(c.kwargs["offline"] for c in ld.call_args_list))
            (self.root / "derived/ld/chr8.READY").unlink()
            with self.assertRaises(FileNotFoundError):
                r.cache(self.root)

    def test_exact_release_pins(self):
        releases = json.loads((r.HERE / "releases.json").read_text())
        registry = r.stats.registry()
        for t in ("ad", "platelet_count"):
            src = r.source_for(registry[t], releases[t])
            self.assertEqual(src["md5"], releases[t]["md5"])
        self.assertEqual(registry["ad"]["md5"], releases["ad"]["metadata_md5"])
        self.assertNotEqual(registry["ad"]["md5"], releases["ad"]["md5"])
        with self.assertRaises(ValueError):
            r.source_for(registry["ad"], dict(releases["ad"], sha256="0"*64))


if __name__ == "__main__":
    unittest.main()
