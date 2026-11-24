import ast
import hashlib
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
ADAPTER = ROOT / 'output/slider_prior_informed_dfreedman_2026-11-17'
DEST = ROOT / 'output/slider_prior_informed_dfreedman_pending_2026-11-17'


def write(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(value if isinstance(value, bytes) else value.replace('\r\n', '\n').encode())


def build():
    for line in (ADAPTER / 'SHA256SUMS').read_text().splitlines():
        digest, name = line.split('  ', 1)
        if hashlib.sha256((ADAPTER / name).read_bytes()).hexdigest() != digest:
            raise RuntimeError('Changed deployed adapter: ' + name)
    for name in ('pending_accounts.py', 'start.sh', 'README.txt', 'VALIDATION.txt'):
        write(DEST / name, (HERE / name).read_text())
    for path in (HERE / 'tests').glob('*.py'):
        write(DEST / 'tests' / path.name, path.read_text())
    write(DEST / 'adapter_SHA256SUMS', (ADAPTER / 'SHA256SUMS').read_bytes())
    for path in DEST.glob('*.py'):
        ast.parse(path.read_text(), feature_version=(3, 6))
    files = sorted(p for p in DEST.rglob('*') if p.is_file() and p.name != 'SHA256SUMS' and '__pycache__' not in p.parts)
    write(DEST / 'SHA256SUMS', ''.join(hashlib.sha256(p.read_bytes()).hexdigest() + '  ' +
                                    p.relative_to(DEST).as_posix() + '\n' for p in files))
    archive = ROOT / 'output/slider_prior_informed_dfreedman_pending_rcc_2026-11-17.zip'
    with zipfile.ZipFile(archive, 'w', compression=zipfile.ZIP_DEFLATED) as z:
        for path in sorted(files + [DEST / 'SHA256SUMS']):
            info = zipfile.ZipInfo(DEST.name + '/' + path.relative_to(DEST).as_posix())
            info.create_system = 3
            info.external_attr = (0o100755 if path.suffix == '.sh' else 0o100644) << 16
            info.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(info, path.read_bytes())
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
    print(archive)
    print('SHA256 ' + hashlib.sha256(archive.read_bytes()).hexdigest())


if __name__ == '__main__':
    build()
