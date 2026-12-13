"""Build a new, verified RCC release without replacing an existing archive."""
from pathlib import Path
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED
import hashlib
import stat

root=Path(__file__).resolve().parents[2]
folder=root/'script/analysis_slider_npmle_unimod_reuse'
archive=root/'output/slider_npmle_unimod_reuse_migration_rcc_2026-12-09.zip'
if archive.exists():raise SystemExit('Release archive already exists; choose a new release name.')
files=sorted(p for p in folder.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.name!='SHA256SUMS.txt')
files += [root/'job/slider_npmle_unimod_reuse',root/'job/submit_slider_npmle_unimod_reuse.sh',root/'job/recover_slider_npmle_unimod_reuse.sh']
digest=lambda b:hashlib.sha256(b).hexdigest()
for p in files:
    if b'\r\n' in p.read_bytes():raise SystemExit('Expected Unix line endings: '+str(p))
checks=folder/'SHA256SUMS.txt'
checks.write_bytes(''.join(digest(p.read_bytes())+'  '+p.relative_to(root).as_posix()+'\n' for p in files).encode())
files.append(checks);archive.parent.mkdir(exist_ok=True)
with ZipFile(archive,'w',compression=ZIP_DEFLATED,compresslevel=9) as z:
    for p in files:
        name=p.relative_to(root).as_posix();info=ZipInfo(name,date_time=(2026,12,9,0,0,0))
        info.create_system=3;info.compress_type=ZIP_DEFLATED
        info.external_attr=(stat.S_IFREG | (0o755 if name.startswith('job/') else 0o644))<<16
        z.writestr(info,p.read_bytes())
with ZipFile(archive) as z:
    assert z.testzip() is None
    assert set(z.namelist())=={p.relative_to(root).as_posix() for p in files}
    allowed_jobs={'job/slider_npmle_unimod_reuse','job/submit_slider_npmle_unimod_reuse.sh','job/recover_slider_npmle_unimod_reuse.sh'}
    assert all(name.startswith('script/analysis_slider_npmle_unimod_reuse/') or name in allowed_jobs for name in z.namelist())
    assert all(not Path(name).is_absolute() and '..' not in Path(name).parts for name in z.namelist())
    assert all((z.getinfo(name).external_attr>>16)&0o111 for name in allowed_jobs)
    for row in z.read(checks.relative_to(root).as_posix()).decode().splitlines():
        sha,name=row.split('  ',1);assert digest(z.read(name))==sha
        assert z.read(name)==(root/name).read_bytes()
print(archive)
print('Verified',len(files),'files;',archive.stat().st_size,'bytes')
print('SHA256',digest(archive.read_bytes()))
archive.with_suffix('.zip.sha256').write_bytes((digest(archive.read_bytes())+'  '+archive.name+'\n').encode())
