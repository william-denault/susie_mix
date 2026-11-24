"""Check/build the private slider environment before any cached-data smoke fits."""
from pathlib import Path
import subprocess
import time

def certify_environment(root,b):
    env=root/'environment';lib=Path((env/'library.path').read_text().strip())
    files=[env/'library.path',env/'synthetic_fit.csv',env/'sessionInfo.txt']
    for package in ('susieRSlidePrior','susieR','matrixStats','RcppGSL','RcppZiggurat'):
        for path in (lib/package).rglob('*'):
            if path.is_file() and (path.name=='DESCRIPTION' or path.suffix in ('.rdb','.rdx','.so','.dll')):files.append(path)
    if not (lib/'susieRSlidePrior/DESCRIPTION').exists():raise RuntimeError('Slider library missing')
    b.atomic(env/'ENV_READY.json',dict(config_sha256=b.digest(root/'config.json'),library=str(lib),time=time.time(),
      sha256={str(p):b.digest(p) for p in files},
      file_stats={str(p):dict(size=p.stat().st_size,mtime_ns=p.stat().st_mtime_ns) for p in files}))

def verify_environment(root,b):
    record=b.read(root/'environment/ENV_READY.json')
    if record['config_sha256']!=b.digest(root/'config.json'):raise RuntimeError('Environment belongs to another run')
    for path,sha in record['sha256'].items():
        p=Path(path);s=p.stat()
        if record['file_stats'].get(path)!=dict(size=s.st_size,mtime_ns=s.st_mtime_ns):
            if b.digest(p)!=sha:raise RuntimeError('Slider environment changed: '+path)
    return record

def ensure_environment(root,b):
    if (root/'environment/ENV_READY.json').exists():verify_environment(root,b);return
    subprocess.check_call(['bash',str(root/'code/prepare_environment.sh'),str(root),str(root/'code')])
    certify_environment(root,b)
