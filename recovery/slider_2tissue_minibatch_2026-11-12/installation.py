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
    if cfg.get('id')!='two_tissue_20261112' or cfg.get('algorithm')!='full_cohort_SQUAREM_method3_variational_bound_safeguard':
        raise RuntimeError('Unexpected installed analysis configuration')
    if not (branch/'cache/prepared/aggregate.json').exists():
        raise RuntimeError('Original data preparation must be complete before conversion')
    if (branch/'ERROR.json').exists():
        raise RuntimeError('Existing workflow failure: inspect ERROR.json before converting')
    if (branch/'COMPLETE.json').exists():
        raise RuntimeError('Full-cohort experiment already finished; review that checkpoint before converting')
    if not allow_pending and (branch/'pending_submission.json').exists():
        raise RuntimeError('Unresolved submission after draining; no conversion made')
    settings=read(here/'settings.json')
    if not (settings['passes']>=1 and settings['batches']==61 and
            settings['rho0']==1 and settings['rho_offset']>0 and
            settings['rho_decay']==0 and 1<=settings['alpha_max']<=5 and
            1<=settings['max_trials']<=3):
        raise RuntimeError('Invalid frozen minibatch settings')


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
            for name in ('config.json','state.json','prior_history.csv','evaluation_history.csv'):
                if (branch/name).exists():shutil.copyfile(str(branch/name),str(before/name))
            cfg,checkpoint,report=migrate.prepare(branch,read(here/'settings.json'))
            cfgbytes=encoded(cfg)
            changes={'config.json':cfgbytes,'state.json':encoded(checkpoint),
                'minibatch_config.json':encoded(dict(sha256=hashlib.sha256(cfgbytes).hexdigest(),
                     method='ordinary undamped batch EM map; same batch for every SQUAREM evaluation'))}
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
            print('%s: %d eligible genes; %d saved warm starts; 61 batches of %d..%d genes.'%
                (arm,report['eligible_genes'],report['saved_warm_starts'],report['smallest_batch'],report['largest_batch']),flush=True)
        print('Minibatch SQUAREM installed in the existing two-tissue project. Completed fits and all prior history preserved.',flush=True)
