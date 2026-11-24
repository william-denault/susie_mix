import ast
import hashlib
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
BASE = ROOT / 'output/slider_prior_informed_online_zero_v2_2026-11-17/runtime'
DEST = ROOT / 'output/slider_prior_informed_midway3_smoke_2026-11-17'


def write(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(value if isinstance(value, bytes) else value.replace('\r\n', '\n').encode())


def build():
    for line in (BASE / 'SHA256SUMS').read_text().splitlines():
        digest, name = line.split('  ', 1)
        data = (BASE / name).read_bytes()
        if hashlib.sha256(data).hexdigest() != digest:
            raise RuntimeError('Changed frozen baseline: ' + name)
        write(DEST / 'runtime' / name, data)
    write(DEST / 'runtime/SHA256SUMS', (BASE / 'SHA256SUMS').read_bytes())
    for name in ('smoke.py','smoke.R','setup_job','fit_job','start.sh','status.sh','retry_oom.sh','README.txt','VALIDATION.txt'):
        write(DEST / name, (HERE / name).read_text())
    for path in (HERE / 'tests').glob('*'):
        if path.is_file():
            write(DEST / 'tests' / path.name, path.read_text())
    ast.parse((DEST / 'smoke.py').read_text(), feature_version=(3, 6))
    files = sorted(p for p in DEST.rglob('*') if p.is_file() and p != DEST / 'SHA256SUMS' and '__pycache__' not in p.parts)
    write(DEST / 'SHA256SUMS', ''.join(hashlib.sha256(p.read_bytes()).hexdigest() + '  ' +
                                    p.relative_to(DEST).as_posix() + '\n' for p in files))
    archive = ROOT / 'output/slider_prior_informed_midway3_smoke_rcc_2026-11-17.zip'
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
