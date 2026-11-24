"""One additional reviewed attempt, bound to an exact frozen evaluation input."""
import time
from pathlib import Path
import minibatch as mb
import quota_report as qr

def limits(root, directory, genes):
    root=Path(root); directory=Path(directory)
    policy=mb.read(root/'code/quota_retry_policy.json')
    path=root/'repairs/quota_resume_2026-11-13/allowances.json'
    if mb.sha(path)!=policy['allowances_sha256']:
        raise RuntimeError('Reviewed quota retry allowances changed')
    allowances=mb.read(path)
    selected=allowances.get(directory.name, {})
    out={g:3 for g in genes}
    for g in genes:
        if g not in selected:continue
        r=selected[g]
        if (r['input_sha256']!=mb.cached_sha(directory/'input.rds') or
            r['allowed_attempts']!=r['previous_attempts']+1 or r['previous_attempts']<3):
            raise RuntimeError('Quota retry allowance belongs to another input or attempt budget')
        out[g]=r['allowed_attempts']
    return out

def storage_ok(root):
    """Defer new work near quota; keep the already-reserved controller successor."""
    p=Path(root)/'quota_guard.json';now=time.time()
    report_time=None
    try:
        snapshot=qr.read_current()
        used,soft,hard=(snapshot[k] for k in ('used','soft','hard'))
        report_time=snapshot['checked']
        ok=soft-used>=50000 and hard-used>=100000
        message='soft headroom %d; hard headroom %d files; report age %.0f seconds'%(soft-used,hard-used,now-report_time)
    except (OSError,ValueError,RuntimeError) as exc:
        ok=False;message='quota check unavailable: '+str(exc)
    mb.atomic(p,dict(checked=now,report_time=report_time,ok=ok,message=message))
    if not ok:print('Storage guard: waiting; '+message,flush=True)
    return ok

def status(root):
    p=Path(root)/'quota_guard.json'
    if p.exists():
        x=mb.read(p)
        print('Storage guard: '+('ready; ' if x['ok'] else 'waiting; ')+x['message'])
