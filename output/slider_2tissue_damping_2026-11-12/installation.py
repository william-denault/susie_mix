"""Transactional conversion helpers used only after the old workers drain."""
import hashlib, json, shutil, time
from pathlib import Path
import migrate, support
from support import read, atomic, encoded, write, digest


def validate_baseline(branch, mb, here, allow_pending=False):
    support.verify_manifest(branch/'code',(here/'baseline_SHA256SUMS').read_bytes())
    if read(branch/'PROJECT.json').get('workflow')!='slider_2tissue_2026-11-12':
        raise RuntimeError('Not the existing two-study project')
    cfg=read(branch/'config.json')
    if cfg.get('id')!='two_tissue_20261112' or cfg.get('algorithm')!='minibatch_SQUAREM_method3_undamped_batch_bound':
        raise RuntimeError('Unexpected installed analysis configuration')
    if not (branch/'cache/prepared/aggregate.json').exists():
        raise RuntimeError('Original data preparation must be complete before conversion')
    if (branch/'ERROR.json').exists():
        raise RuntimeError('Existing workflow failure: inspect ERROR.json before converting')
    if (branch/'COMPLETE.json').exists():
        raise RuntimeError('Minibatch experiment already finished; no schedule change made')
    if not allow_pending and (branch/'pending_submission.json').exists():
        raise RuntimeError('Unresolved submission after draining; no conversion made')
    settings=read(here/'settings.json')
    if settings!=dict(rho0=.25,rho_offset=20,rho_decay=.6):
        raise RuntimeError('Damping settings differ from the supplied example')
    if read(branch/'minibatch_config.json')['sha256']!=digest(branch/'config.json'):
        raise RuntimeError('Frozen minibatch configuration changed')


def protected(branch):
    paths=[branch/'PROJECT.json',branch/'preparation.json',branch/'cache/prepared/input.rds',
           branch/'cache/prepared/input.json',branch/'cache/prepared/aggregate.json']
    paths+=list((branch/'seed').glob('*'))+list((branch/'lib').glob('*'))
    return {str(p):digest(p) for p in paths if p.is_file()}


def verify_protected(plan):
    for p,wanted in plan['protected'].items():
        if digest(p)!=wanted:raise RuntimeError('Frozen analysis input changed: '+p)
    for p,wanted in plan['migration']['input_hashes'].items():
        if digest(p)!=wanted:raise RuntimeError('Saved evaluation input changed: '+p)
    for p,wanted in plan['migration']['result_stamps'].items():
        st=Path(p).stat()
        if dict(size=st.st_size,mtime_ns=st.st_mtime_ns)!=wanted:
            raise RuntimeError('Completed gene output changed during conversion: '+p)


def install(branch,mb,here,state,drained):
    old=(here/'baseline_SHA256SUMS').read_bytes();new=(here/'runtime/SHA256SUMS').read_bytes()
    if not drained():raise RuntimeError('Workers/controllers still active; no code swap')
    with mb.lock(branch/'.launch.lock'),mb.lock(branch/'.controller.lock'):
        planfile=state/'PLAN.json'
        if not planfile.exists():
            validate_baseline(branch,mb,here)
            before=state/'before';before.mkdir(exist_ok=True)
            for name in ('config.json','minibatch_config.json','state.json','prior_history.csv','evaluation_history.csv'):
                if (branch/name).exists():shutil.copyfile(str(branch/name),str(before/name))
            cfg,checkpoint,report=migrate.prepare(branch,read(here/'settings.json'))
            cfgbytes=encoded(cfg)
            changes={'config.json':cfgbytes,
                'minibatch_config.json':encoded(dict(sha256=hashlib.sha256(cfgbytes).hexdigest(),
                     method='scheduled damped batch EM map; rho and genes fixed within each SQUAREM update')),
                'damping_schedule.json':encoded(dict(formula='0.25 * (20 / (20 + t - 1)) ** 0.6',
                     counter='t=1 at each arm first_damped_update; increments once per accepted batch',
                     arms=report['arms'],settings=report['settings']))}
            updates={}
            for rel,data in changes.items():
                after=state/'after'/rel;write(after,data)
                target=branch/rel
                updates[rel]=dict(old=digest(target) if target.exists() else None,
                    new=hashlib.sha256(data).hexdigest())
            atomic(planfile,dict(branch=str(branch),manifest=hashlib.sha256(new).hexdigest(),
                protected=protected(branch),updates=updates,migration=report,time=time.time()))
        plan=read(planfile)
        if plan['branch']!=str(branch) or plan['manifest']!=hashlib.sha256(new).hexdigest():
            raise RuntimeError('Different conversion transaction')
        verify_protected(plan)
        support.patch_code(branch,state,old,new)
        for rel,change in plan['updates'].items():
            target=support.inside(branch/rel,branch);after=state/'after'/rel
            current=digest(target) if target.exists() else None
            if current not in (change['old'],change['new']) or digest(after)!=change['new']:
                raise RuntimeError('Checkpoint/configuration changed during conversion: '+rel)
            write(target,after.read_bytes())
        mb.HASH_CACHE.clear();mb.verify_code(branch/'code');verify_protected(plan)
        atomic(state/'INSTALLED.json',dict(time=time.time(),fitted_results_preserved=True,
            worker_jobs_cancelled=0,settings=plan['migration']['settings'],arms=plan['migration']['arms']))
        for arm,report in plan['migration']['arms'].items():
            print('%s: scheduled damping from update %d (pass %d, batch %d); started update preserved: %s.'%
                (arm,report['first_damped_update'],report['first_damped_pass'],report['first_damped_batch'],
                 report['preserved_started_update']),flush=True)
        print('Scheduled damping installed. Fitted state, inputs, results, batch assignments and prior history unchanged.',flush=True)
