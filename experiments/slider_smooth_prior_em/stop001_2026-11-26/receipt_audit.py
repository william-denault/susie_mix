"""Verify changed committed receipts by their unchanged aggregate and native fits.

Historical journals and receipts are never rewritten here. A separate, hash-bound
certificate permits replay only when the committed sufficient statistics agree.
"""
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import time
import uuid


def scientific_receipt(value):
    # These fields identify the execution, not its result. All other fields,
    # including input/control/result hashes, counts and diagnostics, must agree.
    return {k:v for k,v in value.items() if k not in ('job','time')}


def write_once_receipt(path,value,b):
    """Atomic no-overwrite publication, including a late duplicate worker."""
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_name(path.name+'.new.'+uuid.uuid4().hex)
    try:
        with tmp.open('x') as f:
            json.dump(value,f,sort_keys=True,indent=2);f.write('\n');f.flush();os.fsync(f.fileno())
        try:
            os.link(str(tmp),str(path))
        except FileExistsError:
            if path.is_symlink() or scientific_receipt(b.read(path))!=scientific_receipt(value):
                raise RuntimeError('Existing completion differs; refusing to overwrite receipt: '+str(path))
            # The original bytes, job/time and checksum stay unchanged.
    finally:
        if tmp.exists(): tmp.unlink()


def alias_path(area,key):
    return area/'receipt_audit'/'aliases'/(key.replace(':','_')+'.json')


def count_matrix(rows,tissues,r):
    for z in rows:
        if z['tissues']!=tissues: raise RuntimeError('Receipt tissue order changed')
        r.valid_matrix(z['counts'],len(tissues))
    return [[math.fsum(z['counts'][t][j] for z in rows) for j in range(17)] for t in range(len(tissues))]


def validate_native(root,directory,key,receipt,migration,cache,tissues,code,p,r,b):
    it,index=r.split_task(key)
    # Original unchanged checks establish source, prior, fit and numerical identity.
    checked=p.completion(root,key,migration,cache,tissues)
    controls=receipt.get('fit_controls',{})
    if (checked is None or it<1 or (controls.get('mode'),controls.get('max_iter'),controls.get('tol'))!=('capped100',100,.001)):
        raise RuntimeError('Changed committed receipt is outside the validated capped-fit policy: '+key)
    binding=b.read(r.binding_path(root,key))
    if len(receipt['audit'])!=len(tissues): raise RuntimeError('Wrong receipt audit dimensions')
    rows=[]
    for tissue,counts,audit in zip(tissues,receipt['counts'],receipt['audit']):
        if audit['tissue']!=tissue: raise RuntimeError('Wrong receipt audit order')
        row=dict(audit);row.update(dict(zip(r.old.COLS,counts)));rows.append(row)
    directory.mkdir(parents=True,exist_ok=True)
    source=r.receipt_path(root,key);before=b.digest(source);fit_before=b.digest(r.fit_path(root,key))
    backup=directory/'current_receipt.json'
    if backup.exists() and b.digest(backup)!=before: raise RuntimeError('Receipt changed during previous audit')
    if not backup.exists(): shutil.copyfile(str(source),str(backup))
    r.old.writecsv(directory/'expected_counts.csv',rows)
    r.old.writecsv(directory/'expected_identity.csv',[dict(index=index,iteration=it,stage=receipt['stage'],
        batch=binding['batch'],config_sha256=receipt['config_sha256'],numerical_policy_sha256=receipt['numerical_policy_sha256'],
        prior_file=binding['prior_file'],input_file=cache['genes'][str(index)]['path'])])
    result=directory/'validation_result.csv'
    if result.exists(): result.unlink()
    with (directory/'validation.out').open('w') as out,(directory/'validation.err').open('w') as err:
        process=subprocess.run(['Rscript','--vanilla',str(code/'validate_saved_fit.R'),str(root),str(directory)],stdout=out,stderr=err)
    if process.returncode or not result.exists():
        raise RuntimeError('Committed-fit validation did not finish: '+str(directory))
    verdict=r.old.csvrows(result)[0]
    if verdict['valid']!='TRUE':
        raise RuntimeError('Changed committed fit failed native validation: '+key+'; '+verdict.get('reason',''))
    if before!=b.digest(source) or fit_before!=b.digest(r.fit_path(root,key)) or before!=b.digest(backup):
        raise RuntimeError('Fit/receipt changed while auditing: '+key)
    p.completion(root,key,migration,cache,tissues)
    return dict(receipt_sha256=before,result_sha256=fit_before,validation_file=str(result),
                validation_sha256=b.digest(result),receipt_backup=str(backup),time=time.time())


def verify_alias(root,area,commit_path,key,expected,actual,p,r,b,code_hash):
    path=alias_path(area,key)
    if not path.exists(): raise RuntimeError('Consumed receipt changed without a verified alias: '+key)
    alias=b.read(path);batch=b.read(Path(alias['batch_audit']))
    if (alias.get('task')!=key or alias.get('expected_receipt_sha256')!=expected
            or alias.get('current_receipt_sha256')!=actual or alias.get('code_sha256')!=code_hash
            or alias.get('commit_sha256')!=r.old.cached_hash(commit_path)
            or alias['batch_audit_sha256']!=r.old.cached_hash(alias['batch_audit'])
            or batch.get('commit_sha256')!=alias['commit_sha256']
            or batch.get('current_receipt_sha256',{}).get(key)!=actual
            or batch.get('original_receipt_sha256',{}).get(key)!=expected
            or batch.get('counts_sha256')!=r.object_hash(b.read(commit_path)['counts'])
            or not batch.get('exact_aggregate_match') or key not in batch.get('changed_tasks',[])):
        raise RuntimeError('Invalid committed-receipt audit certificate: '+key)
    validation=alias['native_validation']
    if (validation['receipt_sha256']!=actual
            or r.old.cached_hash(validation['receipt_backup'])!=actual
            or r.old.cached_hash(validation['validation_file'])!=validation['validation_sha256']
            or r.old.csvrows(Path(validation['validation_file']))[0]['valid']!='TRUE'):
        raise RuntimeError('Changed committed receipt lost its native-validation proof: '+key)
    if r.old.cached_hash(r.fit_path(root,key))!=validation['result_sha256']:
        raise RuntimeError('Audited committed fit changed: '+key)


def audit_committed_receipts(root,area,code,migration,cache,tissues,p,r,b,code_hash):
    paths=sorted((r.workspace(root)/'updates').glob('update_*.json'))
    records=r.reconcile(root,p.configuration(root)[0]);queue=b.queue()
    active=set()
    ids={z['job'] for z in queue}
    for job in records:
        if job['kind']=='worker':
            it=job.get('iteration') if job.get('iteration') is not None else job['row']['iteration']
            for pos,index in enumerate(job['indices']):
                if job['job']+'_'+str(pos) in ids: active.add(r.task(it,index))
    changes=[];scanned=0
    for position,path in enumerate(paths,1):
        commit_hash=b.digest(path);c=b.read(path)
        if len(set(c['tasks']))!=len(c['tasks']) or set(c['receipt_sha256'])!=set(c['tasks']):
            raise RuntimeError('Invalid commit task/receipt list')
        actual={key:b.digest(r.receipt_path(root,key)) for key in c['tasks']}
        changed=[key for key in c['tasks'] if actual[key]!=c['receipt_sha256'][key]]
        scanned+=len(c['tasks'])
        if changed:
            if active&set(changed): raise RuntimeError('Changed committed gene still has an active worker; use resume.sh after it finishes')
            rows=[b.read(r.receipt_path(root,key)) for key in c['tasks']]
            summed=count_matrix(rows,tissues,r)
            r.valid_matrix(c['counts'],len(tissues))
            # Exact equality is deliberate: no numerical relaxation of saved EM updates.
            if summed!=c['counts']:
                difference=max(abs(a-v) for cr,sr in zip(summed,c['counts']) for a,v in zip(cr,sr))
                raise RuntimeError('Committed counts differ in '+path.name+' (max abs difference '+str(difference)+'); no history modified')
            directory=area/'receipt_audit'/path.stem;directory.mkdir(parents=True,exist_ok=True)
            native={}
            for key in changed:
                if alias_path(area,key).exists():
                    verify_alias(root,area,path,key,c['receipt_sha256'][key],actual[key],p,r,b,code_hash)
                    native[key]=b.read(alias_path(area,key))['native_validation']
                    # Recheck fit/cache and match the fit hash validated on the previous run.
                    p.completion(root,key,migration,cache,tissues)
                    if r.old.cached_hash(r.fit_path(root,key))!=native[key]['result_sha256']:
                        raise RuntimeError('Previously audited fit changed: '+key)
                else:
                    r.atomic(area/'startup.json',dict(state='VALIDATING_CHANGED_RECEIPT',task=key,
                              update=path.name,checked_receipts=scanned,time=time.time(),job=os.environ.get('SLURM_JOB_ID')))
                    z=rows[c['tasks'].index(key)]
                    native[key]=validate_native(root,directory/key.replace(':','_'),key,z,migration,cache,tissues,code,p,r,b)
            if b.digest(path)!=commit_hash or any(b.digest(r.receipt_path(root,k))!=v for k,v in actual.items()):
                raise RuntimeError('Journal or receipt changed during committed-count audit')
            certificate=dict(commit_file=str(path),commit_sha256=commit_hash,
                 original_receipt_sha256=c['receipt_sha256'],current_receipt_sha256=actual,
                 changed_tasks=changed,exact_aggregate_match=True,counts_sha256=r.object_hash(summed),code_sha256=code_hash)
            certfile=directory/'BATCH_AUDIT.json'
            if certfile.exists() and b.read(certfile)!=certificate: raise RuntimeError('Batch audit changed on restart')
            if not certfile.exists(): r.atomic(certfile,certificate)
            for key in changed:
                alias=dict(task=key,expected_receipt_sha256=c['receipt_sha256'][key],current_receipt_sha256=actual[key],
                    commit_sha256=commit_hash,batch_audit=str(certfile),batch_audit_sha256=b.digest(certfile),
                    native_validation=native[key],code_sha256=code_hash)
                destination=alias_path(area,key)
                if destination.exists() and b.read(destination)!=alias: raise RuntimeError('Receipt alias changed on restart')
                if not destination.exists(): r.atomic(destination,alias)
                changes.append(dict(task=key,update=path.name))
            print('Validated '+path.name+': identical aggregate counts; '+str(len(changed))+' changed receipt(s)',flush=True)
        r.atomic(area/'startup.json',dict(state='AUDITING_COMMITTED_RECEIPTS',checked_updates=position,
            checked_receipts=scanned,total_updates=len(paths),time=time.time(),job=os.environ.get('SLURM_JOB_ID')))
    r.atomic(area/'receipt_audit/SUMMARY.json',dict(checked_updates=len(paths),checked_receipts=scanned,
             changed_receipts=changes,code_sha256=code_hash,time=time.time()))
