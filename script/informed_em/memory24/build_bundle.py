import ast, hashlib, zipfile
from pathlib import Path
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[2]
BASE=ROOT/'output/slider_prior_informed_online_zero_v2_2026-11-17/runtime'
PREVIOUS=ROOT/'output/slider_prior_informed_memory32_2026-11-17'
DEST=ROOT/'output/slider_prior_informed_memory24_2026-11-17'

def write(p,value):
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_bytes(value if isinstance(value,bytes) else value.replace('\r\n','\n').encode())

def build():
    # Preserve and verify the deployed artifacts used as upgrade baselines.
    for folder in (BASE,PREVIOUS):
        for line in (folder/'SHA256SUMS').read_text().splitlines():
            digest,name=line.split('  ',1)
            if hashlib.sha256((folder/name).read_bytes()).hexdigest()!=digest:
                raise RuntimeError('Changed baseline: '+str(folder/name))
    text=(BASE/'minibatch.py').read_text()
    node=next(n for n in ast.parse(text).body if isinstance(n,ast.FunctionDef) and n.name=='submit')
    submit=ast.get_source_segment(text,node)
    replacements=[
      ("    cmd=['sbatch','--parsable','--export=ALL','--time=23:00:00',",
       "    memory_mib=resource_memory(branch,task)\n    cmd=['sbatch','--parsable','--export=ALL','--mem='+str(memory_mib),'--time=23:00:00',"),
      ("    cmd += [str(branch/'code'/('worker_job' if task else 'controller_job')),str(branch)]",
       "    script=branch/'code/worker_job' if task else RESOURCE_DIR/'controller_job'\n    cmd += [str(script),str(branch)]"),
      ("    if task: cmd.append(str(Path(task['directory'])/'task.json'))",
       "    if task: cmd.append(str(Path(task['directory'])/'task.json'))\n    else: cmd.append(str(RESOURCE_DIR))"),
      ("    payload=dict(kind=kind,command=cmd,time=time.time(),task=task)",
       "    payload=dict(kind=kind,command=cmd,time=time.time(),task=task,requested_memory_mib=memory_mib)")]
    for before,after in replacements:
        if submit.count(before)!=1:raise RuntimeError('Unexpected base submit function')
        submit=submit.replace(before,after)
    write(DEST/'resource_submit.py',submit+'\n')
    for name in ('support.py','control.py','install.py','controller_job','start.sh','status.sh','README.txt','VALIDATION.txt'):
        if (HERE/name).exists():write(DEST/name,(HERE/name).read_text())
    for p in (HERE/'tests').glob('*.py'):write(DEST/'tests'/p.name,p.read_text())
    write(DEST/'baseline_SHA256SUMS',(BASE/'SHA256SUMS').read_bytes())
    write(DEST/'previous_adapter_SHA256SUMS',(PREVIOUS/'SHA256SUMS').read_bytes())
    manifest=''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.relative_to(DEST).as_posix()+'\n'
      for p in sorted(DEST.rglob('*')) if p.is_file() and p.name!='SHA256SUMS' and '__pycache__' not in p.parts)
    write(DEST/'SHA256SUMS',manifest)
    archive=ROOT/'output/slider_prior_informed_memory24_rcc_2026-11-17.zip'
    with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for p in sorted(DEST.rglob('*')):
            if not p.is_file() or '__pycache__' in p.parts:continue
            info=zipfile.ZipInfo(DEST.name+'/'+p.relative_to(DEST).as_posix());info.create_system=3
            info.external_attr=(0o100755 if p.suffix=='.sh' or p.name.endswith('_job') else 0o100644)<<16
            info.compress_type=zipfile.ZIP_DEFLATED;z.writestr(info,p.read_bytes())
    with zipfile.ZipFile(archive) as z:assert z.testzip() is None
    print(archive);print('SHA256 '+hashlib.sha256(archive.read_bytes()).hexdigest())

if __name__=='__main__':build()
