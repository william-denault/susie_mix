"""Fetch exact public source tarballs; record and verify package identities."""
import concurrent.futures
import hashlib
import io
import json
import tarfile
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
PACKAGES = [('cpp11','0.5.5'),('cpp11armadillo','0.5.4'),
            ('R.methodsS3','1.8.2'),('R.oo','1.27.1'),('R.utils','2.13.0'),
            ('RcppGSL','0.3.13'),('RcppZiggurat','0.1.8'),
            ('matrixStats','1.5.0'),('data.table','1.18.6.1')]


def identity(data):
    with tarfile.open(fileobj=io.BytesIO(data), mode='r:gz') as tar:
        member = next(m for m in tar.getmembers() if m.name.count('/')==1 and m.name.endswith('/DESCRIPTION'))
        text = tar.extractfile(member).read().decode('utf-8')
    fields = {}
    for line in text.splitlines():
        if line and not line[0].isspace() and ':' in line:
            key, value = line.split(':',1); fields[key] = value.strip()
    return fields


def fetch(item):
    package, version = item
    name = package + '_' + version + '.tar.gz'
    target = HERE / 'source' / name
    provenance = target.with_suffix(target.suffix+'.json')
    if target.exists() and provenance.exists():
        record = json.loads(provenance.read_text()); data = target.read_bytes()
        if hashlib.sha256(data).hexdigest()!=record['sha256']:
            raise RuntimeError('Cached source checksum changed: '+name)
    else:
        failures = []
        for host in ('https://cloud.r-project.org', 'https://cran.r-project.org'):
            for path in ('/src/contrib/'+name, '/src/contrib/Archive/'+package+'/'+name):
                url = host+path
                try:
                    with urllib.request.urlopen(url,timeout=90) as response:
                        data = response.read()
                    fields = identity(data)
                    if fields['Package']!=package or fields['Version']!=version:
                        raise RuntimeError('Unexpected package identity at '+url)
                    record = dict(package=package,version=version,file=name,url=url,
                                  sha256=hashlib.sha256(data).hexdigest())
                    target.parent.mkdir(parents=True,exist_ok=True)
                    target.write_bytes(data);provenance.write_text(json.dumps(record,indent=2)+'\n')
                    break
                except Exception as exc:
                    failures.append(str(exc))
            else:
                continue
            break
        else:
            raise RuntimeError(name+': '+'; '.join(failures))
    fields = identity(data)
    if (fields['Package'],fields['Version'])!=item:
        raise RuntimeError('Incorrect source identity: '+name)
    print(name+' '+record['sha256'],flush=True)
    return record


if __name__=='__main__':
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        records = list(pool.map(fetch,PACKAGES))
    (HERE/'source/CRAN_SOURCES.json').write_text(json.dumps(records,indent=2)+'\n')
