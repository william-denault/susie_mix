import ast, hashlib, zipfile
from pathlib import Path

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
BASE=ROOT/'output/slider_prior_informed_em_2026-11-16'
HELD=ROOT/'output/slider_prior_informed_em_held_fix_2026-11-16'
# Preserve the deployed v1 directory/ZIP as an immutable comparison baseline.
DEST=ROOT/'output/slider_prior_informed_online_zero_v2_2026-11-17'

def write(p,data):
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_bytes(data if isinstance(data,bytes) else data.replace('\r\n','\n').encode())

def replace(text,old,new):
    if text.count(old)!=1:raise ValueError('Expected one occurrence: '+old[:100])
    return text.replace(old,new)

def manifest(folder):
    text=''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.relative_to(folder).as_posix()+'\n'
        for p in sorted(folder.rglob('*')) if p.is_file() and p!=folder/'SHA256SUMS' and '__pycache__' not in p.parts)
    write(folder/'SHA256SUMS',text)

def build():
    rt=DEST/'runtime';rt.mkdir(parents=True,exist_ok=True)
    files=['engine.R','fresh_start.R','submission_receipts.py','runtime_order.py',
           'ensure_packages.R','controller_job','worker_job','status.sh',
           'renamed_gene_map.csv','excluded_candidates.csv','source/susieR_0.16.6.tar.gz']
    files += [p.relative_to(BASE).as_posix() for p in (BASE/'script').rglob('*.R')]
    for rel in files:write(rt/rel,(BASE/rel).read_bytes())
    source=(HELD/'minibatch.py').read_text()
    additions=(HERE/'runtime_functions.py').read_text()
    changes={n.name:ast.get_source_segment(additions,n) for n in ast.parse(additions).body if isinstance(n,ast.FunctionDef)}
    nodes=[n for n in ast.parse(source).body if isinstance(n,ast.FunctionDef) and n.name in changes]
    lines=source.splitlines(keepends=True)
    for n in reversed(nodes):lines[n.lineno-1:n.end_lineno]=[changes.pop(n.name)+'\n']
    source=''.join(lines)
    source=source.replace('def main():','\n\n'.join(changes.values())+'\n\ndef main():',1)
    source=replace(source,"        rows=submission_queue(branch,1,20*3600)\n        submit(branch,'controller',rows,dependency=current)",
                   '        ensure_controller_successor(branch,current)')
    source=replace(source,"        rrun(branch,'prepare',branch)\n        rrun(branch,'history',branch)",
                   '        prepare_stage_once(branch,row)')
    write(rt/'minibatch.py',source)
    engine=(BASE/'engine.R').read_text()
    engine=replace(engine,'  sys.source(file.path(code,"fresh_start.R"),globalenv())',
                   '  sys.source(file.path(code,"fresh_start.R"),globalenv())\n  sys.source(file.path(code,"online_start.R"),globalenv())')
    engine=replace(engine,'    if(x$phase!="bootstrap" && any(!file.exists(x$warm$path))) stop("Required warm-start files are missing; no workers should be submitted")',
                   '    mb_check_warm(x$warm)')
    engine=replace(engine,'  if(row$phase!="bootstrap" && any(!file.exists(w$path))) stop("Required warm starts missing")',
                   '  mb_check_warm(w)')
    engine=replace(engine,'  } else updated<-mb_update(x$S,counts,length(genes),x$priors,x$rho)',
                   '  } else if(x$stage==1L) updated<-mb_first_update(x$priors,counts,length(genes),x$rho)\n  else updated<-mb_update(x$S,counts,length(genes),x$priors,x$rho)\n  if(!is.null(updated$initial_S)) mb_save(updated$initial_S,file.path(d,"initial_counts_per_gene.rds"))')
    write(rt/'engine.R',engine);write(rt/'online_start.R',(HERE/'online_start.R').read_text())
    manifest(rt)
    for name in ('migrate.py','start.sh','resume.sh','status.sh','README.txt','VALIDATION.txt'):
        if (HERE/name).exists():write(DEST/name,(HERE/name).read_text())
    for p in (HERE/'tests').glob('*'):
        if p.is_file():write(DEST/'tests'/p.name,p.read_bytes())
    write(DEST/'baseline_SHA256SUMS',(HELD/'updated_SHA256SUMS').read_bytes())
    manifest(DEST)
    archive=ROOT/'output/slider_prior_informed_online_zero_v2_rcc_2026-11-17.zip'
    with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for p in sorted(DEST.rglob('*')):
            if not p.is_file() or '__pycache__' in p.parts:continue
            info=zipfile.ZipInfo(DEST.name+'/'+p.relative_to(DEST).as_posix());info.create_system=3
            info.external_attr=(0o100755 if p.suffix=='.sh' or p.name.endswith('_job') else 0o100644)<<16
            info.compress_type=zipfile.ZIP_DEFLATED;z.writestr(info,p.read_bytes())
    with zipfile.ZipFile(archive) as z:assert z.testzip() is None
    print(archive);print('SHA256 '+hashlib.sha256(archive.read_bytes()).hexdigest())

if __name__=='__main__':build()
