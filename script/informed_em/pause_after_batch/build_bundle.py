import ast
import hashlib
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
BASE = ROOT / 'output/slider_prior_informed_dfreedman_2026-11-17'
DEST = ROOT / 'output/slider_prior_informed_pause_after_batch_2026-11-17'


def write(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data if isinstance(data, bytes) else data.replace('\r\n', '\n').encode())


def build():
    for line in (BASE / 'SHA256SUMS').read_text().splitlines():
        digest, name = line.split('  ', 1)
        assert hashlib.sha256((BASE / name).read_bytes()).hexdigest() == digest, name
    for name in ('support.py', 'resource_submit.py', 'controller_job', 'baseline_SHA256SUMS', 'previous_adapter_SHA256SUMS'):
        write(DEST / name, (BASE / name).read_bytes())
    write(DEST / 'freedman_SHA256SUMS', (BASE / 'SHA256SUMS').read_bytes())
    for name in ('pause.py', 'control.py', 'README.txt', 'VALIDATION.txt'):
        write(DEST / name, (HERE / name).read_text())
    for action in ('start', 'status', 'resume'):
        write(DEST / (action + '.sh'), '#!/usr/bin/env bash\nset -euo pipefail\ncd -- "$(dirname -- "${BASH_SOURCE[0]}")"\nsha256sum -c SHA256SUMS >/dev/null\nexec python3 pause.py ' + action + ' "$@"\n')
    for p in (HERE / 'tests').glob('*.py'):
        write(DEST / 'tests' / p.name, p.read_text())
    fixture = (BASE / 'tests/test_accounts.py').read_text().split('    def test_full_upgrade_preserves_progress_results_and_all_existing_workers')[0]
    fixture = fixture.replace('import install as installer\n', '').replace('import control\n', '').replace('import status\n', '')
    fixture = fixture.replace('DFREEDMAN_BUNDLE', 'PAUSE_BUNDLE').replace("'output/slider_prior_informed_dfreedman_2026-11-17'", "'output/slider_prior_informed_pause_after_batch_2026-11-17'")
    write(DEST / 'tests/fixture.py', fixture)
    for p in DEST.glob('*.py'):
        ast.parse(p.read_text(), feature_version=(3, 6))
    files = sorted(p for p in DEST.rglob('*') if p.is_file() and p.name != 'SHA256SUMS' and '__pycache__' not in p.parts)
    write(DEST / 'SHA256SUMS', ''.join(hashlib.sha256(p.read_bytes()).hexdigest() + '  ' + p.relative_to(DEST).as_posix() + '\n' for p in files))
    archive = ROOT / 'output/slider_prior_informed_pause_after_batch_rcc_2026-11-17.zip'
    with zipfile.ZipFile(archive, 'w', compression=zipfile.ZIP_DEFLATED) as z:
        for p in sorted(files + [DEST / 'SHA256SUMS']):
            info = zipfile.ZipInfo(DEST.name + '/' + p.relative_to(DEST).as_posix())
            info.create_system = 3
            info.external_attr = (0o100755 if p.suffix == '.sh' or p.name.endswith('_job') else 0o100644) << 16
            info.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(info, p.read_bytes())
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
    print(archive)
    print('SHA256 ' + hashlib.sha256(archive.read_bytes()).hexdigest())


if __name__ == '__main__':
    build()
