import csv
import hashlib
import json
import tarfile
import unittest
from pathlib import Path

BUNDLE = Path(__file__).resolve().parents[1]


class PackageBundleTests(unittest.TestCase):
    def test_archives_identity_and_no_native_binaries(self):
        with (BUNDLE / 'install_sources.csv').open() as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 11)
        for row in rows:
            archive = BUNDLE / row['file']
            self.assertEqual(hashlib.sha256(archive.read_bytes()).hexdigest(), row['sha256'])
            self.assertEqual(hashlib.md5(archive.read_bytes()).hexdigest(), row['md5'])
            with tarfile.open(archive) as tf:
                names = tf.getnames()
                for member in tf.getmembers():
                    self.assertFalse(member.name.startswith('/') or '..' in member.name.split('/'))
                description = tf.extractfile(row['package'] + '/DESCRIPTION').read().decode()
                fields = dict(line.split(': ', 1) for line in description.splitlines() if ': ' in line and not line.startswith((' ', '\t')))
                self.assertEqual(fields['Package'], row['package'])
                self.assertEqual(fields['Version'], row['version'])
                self.assertFalse(any(n.endswith(('.so', '.dll', '.o')) for n in names))

    def test_source_provenance_covers_every_slider_file(self):
        provenance = json.loads((BUNDLE / 'SOURCE_PROVENANCE.json').read_text())
        with tarfile.open(BUNDLE / 'source/susieRSlidePrior_0.3.0.tar.gz') as tf:
            observed = {m.name.split('/', 1)[1]:hashlib.sha256(tf.extractfile(m).read()).hexdigest() for m in tf.getmembers() if m.isfile()}
        self.assertEqual(observed, provenance['slider_files_sha256_lf_normalized'])
        self.assertIn('src/slider_prior.cpp', observed)
        self.assertIn('R/slider_prior.R', observed)

    def test_private_environment_build_and_fit(self):
        for name in ('setup_job', 'fit_job'):
            text = (BUNDLE / name).read_text()
            self.assertIn('module load gsl', text)
            self.assertIn('R_LIBS="$smoke_work/r_library" R_LIBS_USER="$smoke_work/r_library"', text)
            self.assertNotIn('$source_branch/r_library', text)
            self.assertNotIn('scancel', text)
        setup = (BUNDLE / 'setup_job').read_text()
        steps = ['install_packages.R', 'verify_packages.R', 'smoke.R', 'submit-fits']
        self.assertEqual(sorted(setup.index(s) for s in steps), [setup.index(s) for s in steps])
        self.assertIn('PRIVATE_PACKAGES_PASS.txt', (BUNDLE / 'fit_job').read_text())

    def test_science_and_runtime_unchanged(self):
        old = BUNDLE.parent / 'slider_prior_informed_midway3_smoke_2026-11-17'
        self.assertEqual((BUNDLE / 'smoke.R').read_bytes(), (old / 'smoke.R').read_bytes())
        for line in (old / 'runtime/SHA256SUMS').read_text().splitlines():
            digest, name = line.split('  ', 1)
            self.assertEqual(hashlib.sha256((BUNDLE / 'runtime' / name).read_bytes()).hexdigest(), digest)


if __name__ == '__main__':
    unittest.main()
