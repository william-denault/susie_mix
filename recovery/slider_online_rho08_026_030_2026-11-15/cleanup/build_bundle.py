"""Build with LF line endings and verify every archived member against SHA256SUMS."""
import ast
import hashlib
from pathlib import Path
import zipfile

root = Path(__file__).resolve().parent
destination = root.parents[1] / 'output/slider_cleanup_000_022_rcc_2026-11-13.zip'
files = sorted(p for p in root.rglob('*') if p.is_file()
               and p.name != 'SHA256SUMS' and '__pycache__' not in p.parts)
for p in files:
    data = p.read_bytes().replace(b'\r\n', b'\n')
    if b'\r' in data:
        raise RuntimeError('Unexpected carriage return: ' + str(p))
    p.write_bytes(data)
    if p.suffix == '.py':
        ast.parse(data.decode('utf-8'), filename=str(p), feature_version=(3, 6))
sums = ''.join(hashlib.sha256(p.read_bytes()).hexdigest() + '  ' +
               p.relative_to(root).as_posix() + '\n' for p in files)
(root / 'SHA256SUMS').write_bytes(sums.encode('ascii'))
files.append(root / 'SHA256SUMS')
destination.parent.mkdir(exist_ok=True)
with zipfile.ZipFile(str(destination), 'w', compression=zipfile.ZIP_DEFLATED) as z:
    for p in sorted(files):
        info = zipfile.ZipInfo(root.name + '/' + p.relative_to(root).as_posix())
        info.create_system = 3
        info.external_attr = (0o100755 if p.name in ('start.sh','cleanup_job') else 0o100644) << 16
        info.compress_type = zipfile.ZIP_DEFLATED
        z.writestr(info, p.read_bytes())
with zipfile.ZipFile(str(destination)) as z:
    assert z.testzip() is None
    for line in z.read(root.name + '/SHA256SUMS').decode('ascii').splitlines():
        wanted, name = line.split('  ', 1)
        data = z.read(root.name + '/' + name)
        assert hashlib.sha256(data).hexdigest() == wanted, name
        assert b'\r' not in data, name
print('Verified bundle:', destination)
print('Files:', len(files), 'bytes:', destination.stat().st_size)
print('ZIP SHA256:', hashlib.sha256(destination.read_bytes()).hexdigest())
