"""One additional reviewed attempt, bound to an exact frozen evaluation input."""
import json, re, subprocess, time
from pathlib import Path
import minibatch as mb

QUOTA_COMMAND='/project2/rcc/rupat/bin/quota.py'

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
    if p.exists():
        cache=mb.read(p)
        if 0<=now-cache.get('checked',0)<300:
            if not cache['ok']:print('Storage guard: waiting; '+cache['message'],flush=True)
            return cache['ok']
    try:
        report=subprocess.check_output([QUOTA_COMMAND],universal_newlines=True,stderr=subprocess.PIPE,timeout=60)
        match=re.search(r'(?m)^\s*mstephens\s+blocks\s+\(group\)[^\n]*\n\s*files\s+\(group\)\s+(\d+)\s+(\d+)\s+(\d+)',report)
        if not match:raise RuntimeError('mstephens file quota was not readable')
        used,soft,hard=map(int,match.groups())
        ok=soft-used>=50000 and hard-used>=100000
        message='soft headroom %d; hard headroom %d files'%(soft-used,hard-used)
    except (OSError,subprocess.SubprocessError,RuntimeError) as exc:
        ok=False;message='quota check unavailable: '+str(exc)
        detail=getattr(exc,'stderr',None)
        if detail:
            if isinstance(detail,bytes):detail=detail.decode(errors='replace')
            message+='; '+detail.strip()[-2000:]
    mb.atomic(p,dict(checked=now,ok=ok,message=message))
    if not ok:print('Storage guard: waiting; '+message,flush=True)
    return ok

def status(root):
    p=Path(root)/'quota_guard.json'
    if p.exists():
        x=mb.read(p)
        print('Storage guard: '+('ready; ' if x['ok'] else 'waiting; ')+x['message'])
