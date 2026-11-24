"""Repair only the known, unconsumed 001:000262 hash mismatch; retain evidence."""
import os
from pathlib import Path
import shutil
import subprocess
import time


def repair(root,p,r,b,code,area,key,migration,cache,tissues):
    directory=area/'repair_gene_000262'
    marker=directory/'REPAIR.json'
    receipt=r.receipt_path(root,key);fit=r.fit_path(root,key)
    if marker.exists():
        action=b.read(marker)['action']
        if action not in ('already_valid','receipt_revalidated','quarantined_for_refit'):
            raise RuntimeError('Unknown repair outcome')
        return
    state=b.read(r.workspace(root)/'STATE.json')
    intent=directory/'QUARANTINE_INTENT.json'
    if intent.exists():
        plan=b.read(intent)
        if key in state['consumed']: raise RuntimeError('Quarantine task unexpectedly consumed')
        for src,name,expected in ((fit,'quarantined_fit.rds',plan['fit_sha256']),
                                  (receipt,'quarantined_receipt.json',plan['receipt_sha256'])):
            dest=directory/name
            if dest.exists():
                if src.exists() or b.digest(dest)!=expected: raise RuntimeError('Ambiguous interrupted quarantine')
            else:
                if b.digest(src)!=expected: raise RuntimeError('Interrupted quarantine source changed')
                os.replace(str(src),str(dest))
        r.atomic(marker,plan['outcome']);return
    if not receipt.exists(): raise RuntimeError('Known damaged receipt is missing; manual inspection needed')
    z=b.read(receipt)
    if z['cached_input_sha256']!=r.old.gene_cache(cache,262):
        raise RuntimeError('Expression cache changed; no repair attempted')
    records=r.reconcile(root,p.configuration(root)[0])
    matching=[j for j in records if j['kind']=='worker' and j.get('iteration')==1 and 262 in j['indices']]
    ids={j['job']+'_'+str(j['indices'].index(262)) for j in matching}
    if any(row['job'] in ids for row in b.queue()):
        raise RuntimeError('Gene 262 is still active; let it finish, then use resume.sh')
    with b.lock(root/'locks/gene_000262.lock'):
        current=b.digest(fit)
        if current==z['result_sha256']:
            p.completion(root,key,migration,cache,tissues)
            r.atomic(marker,dict(action='already_valid',time=time.time()));return
        # Never rewrite a receipt already included in any durable prior update.
        consumed=set(state['consumed'])|set(migration['consumed'])
        for path in (r.workspace(root)/'updates').glob('update_*.json'):
            consumed.update(b.read(path)['tasks'])
        if key in consumed: raise RuntimeError('Damaged fit was already consumed; automatic repair refused')
        if (z.get('fit_controls',{}).get('mode')!='capped100' or z['index']!=262
                or z['config_sha256']!=b.digest(root/'config.json') or z['tissues']!=tissues):
            raise RuntimeError('Known fit identity differs; no repair attempted')
        binding=b.read(r.binding_path(root,key));policy=b.read(p.policy_path(root,key))
        if (z.get('continuous_binding_sha256')!=b.digest(r.binding_path(root,key))
                or z.get('numerical_policy_sha256')!=b.digest(p.policy_path(root,key))
                or z['fit_controls']!=policy or binding['stage']!=z['stage']
                or b.digest(binding['prior_file'])!=binding['prior_sha256']):
            raise RuntimeError('Frozen prior or numerical controls changed; no repair attempted')
        directory.mkdir(parents=True,exist_ok=True)
        # Backup first. Existing backups must match, so interrupted repair is safe.
        for src,name in ((receipt,'original_receipt.json'),(fit,'original_fit.rds')):
            dst=directory/name
            if dst.exists():
                if b.digest(dst)!=b.digest(src): raise RuntimeError('Repair backup differs from current file')
            else:
                tmp=dst.with_name(dst.name+'.copying')
                shutil.copyfile(str(src),str(tmp))
                if b.digest(tmp)!=b.digest(src): raise RuntimeError('File changed during repair backup')
                os.replace(str(tmp),str(dst))
        rows=[]
        for tissue,counts,audit in zip(tissues,z['counts'],z['audit']):
            if audit['tissue']!=tissue: raise RuntimeError('Wrong audit order')
            row=dict(audit);row.update(dict(zip(r.old.COLS,counts)));rows.append(row)
        r.old.writecsv(directory/'expected_counts.csv',rows)
        parameters=dict(index=262,iteration=1,stage=z['stage'],batch=binding['batch'],
                        config_sha256=z['config_sha256'],numerical_policy_sha256=z['numerical_policy_sha256'],
                        prior_file=binding['prior_file'],input_file=cache['genes']['262']['path'])
        r.old.writecsv(directory/'expected_identity.csv',[parameters])
        verdict_file=directory/'validation_result.csv'
        if verdict_file.exists(): verdict_file.unlink()
        with (directory/'validation.out').open('w') as out,(directory/'validation.err').open('w') as err:
            validation=subprocess.run(['Rscript','--vanilla',str(code/'validate_saved_fit.R'),str(root),str(directory)],
                                      stdout=out,stderr=err)
        if b.digest(fit)!=current or b.digest(receipt)!=b.digest(directory/'original_receipt.json'):
            raise RuntimeError('Fit/receipt changed during validation; nothing replaced')
        # A validator infrastructure error must not discard a usable fit.
        if not verdict_file.exists():
            raise RuntimeError('Saved-fit validator did not finish; inspect repair validation logs')
        verdict=r.old.csvrows(verdict_file)[0]
        if validation.returncode!=0: raise RuntimeError('Validator process failed; no receipt repair')
        if verdict['valid']=='TRUE':
            new=dict(z,result_sha256=current,repair=dict(original_receipt_sha256=b.digest(receipt),
                       original_expected_result_sha256=z['result_sha256'],verified_result_sha256=current,
                       validation='all frozen identities, tissue counts and fit audits match',time=time.time()))
            r.atomic(receipt,new)
            p.completion(root,key,migration,cache,tissues)
            action='receipt_revalidated'
        else:
            # Preserve the entire old fit and receipt. Only this unconsumed task
            # is removed from the live results so the unchanged engine can refit.
            action='quarantined_for_refit'
        outcome=dict(task=key,action=action,validation=verdict,time=time.time(),
                            previous_jobs=[j['job'] for j in matching],
                            original_receipt_sha256=b.digest(directory/'original_receipt.json'),
                            preserved_fit=str(directory/'original_fit.rds'))
        if action=='quarantined_for_refit':
            r.atomic(intent,dict(outcome=outcome,fit_sha256=current,receipt_sha256=b.digest(receipt)))
            os.replace(str(fit),str(directory/'quarantined_fit.rds'))
            os.replace(str(receipt),str(directory/'quarantined_receipt.json'))
        r.atomic(marker,outcome)
        print('Gene 262 repair: '+action,flush=True)
