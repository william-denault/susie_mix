"""Create the follow-up without editing any previously delivered bundle."""
import ast
import csv
import gzip
import hashlib
import io
import json
import tarfile
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
BASE = ROOT / 'output/slider_prior_informed_midway3_smoke_2026-11-17'
DEST = ROOT / 'output/slider_prior_informed_midway3_packages_2026-11-17'
SLIDER = Path('C:/Document/Serieux/Travail/Package/git/susieR')
COMMIT = '8f99d4afd953cc621fbc4e3123115bfad18f3126'


def write(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data if isinstance(data, bytes) else data.replace('\r\n', '\n').encode())


def change(text, old, new):
    if text.count(old) != 1:
        raise RuntimeError('Unexpected baseline text: ' + repr(old))
    return text.replace(old, new)


def slider_archive():
    paths = [SLIDER / n for n in ('DESCRIPTION', 'NAMESPACE', 'LICENSE')]
    for name in ('R', 'man', 'data', 'src', 'inst'):
        for p in (SLIDER / name).rglob('*'):
            if not p.is_file():
                continue
            rel = p.relative_to(SLIDER).as_posix()
            if name == 'src' and not (p.suffix in ('.cpp', '.h') or p.name in ('Makevars', 'Makevars.win')):
                continue
            if rel.startswith('inst/datafiles/') or rel in ('inst/code/compute_ss_data.RData', 'inst/code/susie_data.RData', 'inst/code/susie_rss_data.RData'):
                continue
            paths.append(p)
    hashes = {}
    raw = io.BytesIO()
    with gzip.GzipFile(fileobj=raw, mode='wb', mtime=0) as gz:
        with tarfile.open(fileobj=gz, mode='w') as tf:
            for p in sorted(paths):
                rel = p.relative_to(SLIDER).as_posix()
                data = p.read_bytes()
                if p.suffix in ('.R', '.Rd', '.cpp', '.h', '.win') or p.name in ('DESCRIPTION', 'NAMESPACE', 'LICENSE', 'Makevars'):
                    data = data.replace(b'\r\n', b'\n')
                hashes[rel] = hashlib.sha256(data).hexdigest()
                info = tarfile.TarInfo('susieRSlidePrior/' + rel)
                info.size = len(data)
                info.mode = 0o644
                tf.addfile(info, io.BytesIO(data))
    return raw.getvalue(), hashes


def build():
    original_zip = BASE.parent / 'slider_prior_informed_midway3_smoke_rcc_2026-11-17.zip'
    assert hashlib.sha256(original_zip.read_bytes()).hexdigest() == '932c9d47c055d3b69d51531802325c0c9c76cdb740864e3332a03b0e84236216'
    with zipfile.ZipFile(original_zip) as z:
        for item in z.infolist():
            rel = item.filename.split('/', 1)[1]
            if z.read(item) != (BASE / rel).read_bytes():
                raise RuntimeError('Old delivered bundle changed: ' + rel)
            if rel != 'SHA256SUMS':
                write(DEST / rel, z.read(item))

    smoke = (BASE / 'smoke.py').read_text()
    smoke = change(smoke, "LABEL = 'slider_prior_informed_midway3_smoke_2026-11-17'", "LABEL = 'slider_prior_informed_midway3_packages_2026-11-17'")
    smoke = change(smoke, "'--ntasks=1', '--cpus-per-task=1',", "'--ntasks=1', '--cpus-per-task=' + ('2' if kind == 'setup' else '1'),")
    smoke = change(smoke, "'01:00:00' if kind == 'setup'", "'02:00:00' if kind == 'setup'")
    smoke = change(smoke, "('ENVIRONMENT_PASS.txt', 'setup_ERROR.txt', 'PACKAGE_ERROR.txt')", "('package_build_status.txt', 'PRIVATE_PACKAGES_PASS.txt', 'ENVIRONMENT_PASS.txt', 'setup_ERROR.txt', 'PACKAGE_ERROR.txt')")
    smoke = change(smoke, "    summaries = []\n", """    if (work / 'setup_ERROR.txt').exists():
        logs = sorted((work / 'package_logs').glob('*.log'))
        if logs:
            print(str(logs[-1]) + ':\\n' + '\\n'.join(logs[-1].read_text(errors='replace').splitlines()[-20:]))
    if (work / 'private_packages.csv').exists():
        with (work / 'private_packages.csv').open(newline='') as f:
            for row in csv.DictReader(f):
                if row['actual'] != row['expected'] or row['load'] != 'OK' or row['private'] != 'TRUE':
                    print('Private package issue: ' + str(row))
    summaries = []
""")
    write(DEST / 'smoke.py', smoke)
    for name in ('install_packages.R', 'verify_packages.R', 'Makevars.empty', 'setup_job', 'fit_job', 'README.txt', 'VALIDATION.txt'):
        write(DEST / name, (HERE / name).read_text())

    records = json.loads((HERE / 'source/CRAN_SOURCES.json').read_text())
    for record in records:
        data = (HERE / 'source' / record['file']).read_bytes()
        if hashlib.sha256(data).hexdigest() != record['sha256']:
            raise RuntimeError('Changed downloaded source: ' + record['file'])
        record['file'] = 'source/' + record['file']
        write(DEST / record['file'], data)
    slider, source_hashes = slider_archive()
    write(DEST / 'source/susieRSlidePrior_0.3.0.tar.gz', slider)
    for package, version, file in (
        ('susieR', '0.16.6', 'runtime/source/susieR_0.16.6.tar.gz'),
        ('susieRSlidePrior', '0.3.0', 'source/susieRSlidePrior_0.3.0.tar.gz')):
        records.append(dict(package=package, version=version, file=file,
                            sha256=hashlib.sha256((DEST / file).read_bytes()).hexdigest()))
    plan = io.StringIO(newline='')
    writer = csv.DictWriter(plan, fieldnames=('package', 'version', 'file', 'md5', 'sha256'), lineterminator='\n', extrasaction='ignore')
    writer.writeheader()
    for row in records:
        row['md5'] = hashlib.md5((DEST / row['file']).read_bytes()).hexdigest()
        writer.writerow(row)
    write(DEST / 'install_sources.csv', plan.getvalue())
    write(DEST / 'SOURCE_PROVENANCE.json', json.dumps(dict(
        slider_commit=COMMIT, slider_checkout_clean_when_verified=True,
        slider_files_sha256_lf_normalized=source_hashes, sources=records,
        notes='Native binaries excluded; R, C++ and namespace code unchanged. The actual Midway3 three-gene replay remains required.'), indent=2) + '\n')

    tests = (BASE / 'tests/test_smoke.py').read_text().replace('midway3_smoke_2026', 'midway3_packages_2026').replace('midway3_smoke_rcc_2026', 'midway3_packages_rcc_2026')
    tests = change(tests, "self.assertIn('--cpus-per-task=1', args)", "self.assertIn('--cpus-per-task=' + ('2' if any(a.endswith('/setup_job') or a.endswith('\\\\setup_job') for a in args) else '1'), args)")
    write(DEST / 'tests/test_smoke.py', tests)
    for p in (HERE / 'tests').glob('*'):
        if p.is_file():
            write(DEST / 'tests' / p.name, p.read_text())
    ast.parse(smoke, feature_version=(3, 6))
    files = sorted(p for p in DEST.rglob('*') if p.is_file() and p != DEST / 'SHA256SUMS' and '__pycache__' not in p.parts)
    write(DEST / 'SHA256SUMS', ''.join(hashlib.sha256(p.read_bytes()).hexdigest() + '  ' + p.relative_to(DEST).as_posix() + '\n' for p in files))
    archive = DEST.parent / 'slider_prior_informed_midway3_packages_rcc_2026-11-17.zip'
    with zipfile.ZipFile(archive, 'w', compression=zipfile.ZIP_DEFLATED) as z:
        for path in sorted(files + [DEST / 'SHA256SUMS']):
            info = zipfile.ZipInfo(DEST.name + '/' + path.relative_to(DEST).as_posix())
            info.create_system = 3
            info.external_attr = (0o100755 if path.suffix == '.sh' or path.name.endswith('_job') else 0o100644) << 16
            info.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(info, path.read_bytes())
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
    print(archive)
    print('SHA256 ' + hashlib.sha256(archive.read_bytes()).hexdigest())


if __name__ == '__main__':
    build()
