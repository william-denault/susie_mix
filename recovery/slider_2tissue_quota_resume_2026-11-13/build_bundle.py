"""Build the isolated quota repair and narrowly relaxed cleanup queue guard."""
import ast, hashlib, zipfile
from pathlib import Path

root=Path(__file__).resolve().parent
project=root.parents[1]
baseline=project/'recovery/slider_2tissue_parallel_2026-11-13/runtime'
cleanup=project/'recovery/slider_cleanup_000_022_2026-11-13'
def write(p,data):p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(data.replace(b'\r\n',b'\n'))
def replace_once(s,old,new):
    if s.count(old)!=1:raise RuntimeError('Patch baseline changed: '+old[:80])
    return s.replace(old,new)
write(root/'runtime_baseline_SHA256SUMS',(baseline/'SHA256SUMS').read_bytes())
write(root/'cleanup_baseline_SHA256SUMS',(cleanup/'SHA256SUMS').read_bytes())
s=(baseline/'run.py').read_text()
s=replace_once(s,"    failed=[g for g in todo if attempts.get(g,0)>=3]", "    import quota_retry\n    limits=quota_retry.limits(root,d,genes)\n    failed=[g for g in todo if attempts.get(g,0)>=limits[g]]")
s=s.replace('Three attempts exhausted; no gene skipped:','Reviewed worker attempt limit exhausted; no gene skipped:')
s=replace_once(s,"        if not successors:mb.submit(root,'controller',rows,dependency=selfjob)\n        rows=mb.queue()",
    "        if not successors:mb.submit(root,'controller',rows,dependency=selfjob)\n        import quota_retry\n        if not quota_retry.storage_ok(root):return\n        rows=mb.queue()")
s=replace_once(s,"    rows=mb.queue();print('Experiment jobs:'", "    import quota_retry\n    quota_retry.status(root)\n    rows=mb.queue();print('Experiment jobs:'")
write(root/'run_updated.py',s.encode())

# Preserve the original cleanup identity and plan format. Only queue policy,
# its tests, and its documentation change; deletion/archive logic is identical.
for p in cleanup.rglob('*'):
    if p.is_file() and '__pycache__' not in p.parts:
        write(root/'cleanup_update'/p.relative_to(cleanup),p.read_bytes())
s=(cleanup/'cleanup.py').read_text()
s=replace_once(s,"'--format=%i|%100j|%T|%r']", "'--format=%i|%100j|%T|%r|%Z|%o']")
s=replace_once(s,'if len(fields) != 4:', 'if len(fields) != 6:')
s=replace_once(s,'jid, name, state, reason = fields','jid, name, state, reason, workdir, command = fields')
s=replace_once(s,"        if state == 'PENDING' and reason == 'JobHeldUser':\n            continue\n        raise RuntimeError",
    "        if state == 'PENDING' and reason == 'JobHeldUser':\n            continue\n"
    "        two = '/project2/mstephens/wdenault/susie_mix_2tissue'\n"
    "        allowed = {'slide_online_c_two_tissue_20261112': two + '/code/controller_job',\n"
    "                   'slide_online_f_two_tissue_20261112': two + '/code/worker_job'}\n"
    "        if name in allowed and workdir == two and command.split() and command.split()[0] == allowed[name]:\n"
    "            continue\n        raise RuntimeError")
s=s.replace('Both EM workflows remain stopped/held; no jobs were submitted.',
            'Original EM remains stopped/held; independent SQUAREM jobs may continue. No jobs were submitted by cleanup.')
write(root/'cleanup_update/cleanup.py',s.encode())
tests=(cleanup/'tests/test_cleanup.py').read_text()
tests=tests.replace('99|cleanup|RUNNING|None\\n1|old|PENDING|JobHeldUser\\n',
                    '99|cleanup|RUNNING|None|/tmp|/tmp/job\\n1|old|PENDING|JobHeldUser|/tmp|/tmp/job\\n')
tests=tests.replace('1|worker|RUNNING|None\\n','1|worker|RUNNING|None|/tmp|/tmp/job\\n')
tests=tests.replace('1|controller|PENDING|BeginTime\\n','1|controller|PENDING|BeginTime|/tmp|/tmp/job\\n')
write(root/'cleanup_update/tests/test_cleanup.py',tests.encode())
readme=(cleanup/'README.txt').read_text()
readme=readme.replace('Both analyses must remain stopped/held during the plan and apply. The queue\ncheck allows this maintenance job and explicitly user-held pending jobs only.',
    'The original 27-tissue EM must remain stopped/held. The reviewed two-tissue\ncontroller/worker names are allowed only with their exact independent project\nworking directory and job script. All other active jobs still block cleanup.')
write(root/'cleanup_update/README.txt',readme.encode())
write(root/'cleanup_update/VALIDATION.txt', (cleanup/'VALIDATION.txt').read_bytes()+
    b'\nConcurrency extension: queue guard also tested for exact two-tissue job\nname, command and working directory; deletion scope and archive logic unchanged.\n')
def checksums(folder):
    files=sorted(p for p in folder.rglob('*') if p.is_file() and p.name!='SHA256SUMS' and '__pycache__' not in p.parts)
    data=''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.relative_to(folder).as_posix()+'\n' for p in files)
    write(folder/'SHA256SUMS',data.encode())
checksums(root/'cleanup_update')
files=sorted(p for p in root.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p!=root/'SHA256SUMS')
for p in files:
    write(p,p.read_bytes())
    if p.suffix=='.py':ast.parse(p.read_text(),feature_version=(3,6))
write(root/'SHA256SUMS',''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.relative_to(root).as_posix()+'\n' for p in files).encode())
files.append(root/'SHA256SUMS')
out=project/'output/slider_2tissue_quota_resume_rcc_2026-11-13.zip'
with zipfile.ZipFile(str(out),'w',compression=zipfile.ZIP_DEFLATED) as z:
    for p in files:
        info=zipfile.ZipInfo(root.name+'/'+p.relative_to(root).as_posix());info.create_system=3
        info.external_attr=(0o100755 if p.name in ('start_detached.sh','repair_job','start.sh','cleanup_job') else 0o100644)<<16
        info.compress_type=zipfile.ZIP_DEFLATED;z.writestr(info,p.read_bytes())
with zipfile.ZipFile(str(out)) as z:
    assert z.testzip() is None
    for line in z.read(root.name+'/SHA256SUMS').decode().splitlines():
        wanted,name=line.split('  ',1);data=z.read(root.name+'/'+name)
        assert hashlib.sha256(data).hexdigest()==wanted and b'\r' not in data,name
print('Verified ZIP:',out,'bytes:',out.stat().st_size)
