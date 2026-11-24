import argparse
from pathlib import Path
import support as s

def install(branch):
    branch=Path(branch).resolve();mb=s.load_runtime(branch)
    s.verify_previous_adapter(branch)
    adapter=branch/'resource_controls'/s.TAG;record=branch/'repairs'/s.TAG
    if adapter.is_symlink() or record.is_symlink() or branch not in adapter.resolve().parents or branch not in record.resolve().parents:
        raise RuntimeError('Unexpected resource adapter path')
    s.copy_adapter(adapter);record.mkdir(parents=True,exist_ok=True)
    get_queue=lambda:s.queue(mb)
    with mb.lock(record/'.install.lock'),mb.lock(branch/'.launch.lock'):
        # Recover only holds journaled by this adapter, never pre-existing holds.
        s.release_journal(mb,record,get_queue)
        for name in ('ERROR.json','pending_submission.json'):
            if (branch/name).exists():raise RuntimeError('Inspect '+str(branch/name)+' before changing resources')
        if (branch/'DONE.json').exists():print('Experiment already complete; no jobs changed.');return
        rows=get_queue();s.check_workers(mb,branch,rows)
        if s.controller_is_adapted(mb,branch,adapter,rows):
            print('24 GiB submission policy already active; running workers unchanged.');return
        # The resident controller may hold its lock while waiting for queue
        # capacity. Stop only registered controllers first, then acquire the
        # released lock. The unchanged engine recovers any interrupted atomic
        # commit/publication when its replacement resumes.
        s.stop_controllers(mb,branch,record,get_queue)
        with s.wait_lock(mb,branch/'.controller.lock'):
            # Recheck after Slurm confirms all previous controllers stopped.
            mb.verify_inputs(branch)
            for name in ('ERROR.json','pending_submission.json'):
                if (branch/name).exists():raise RuntimeError('Inspect '+str(branch/name)+' before controller replacement')
            tune_error=None
            try:
                updated=s.tune_pending(mb,branch,record,get_queue)
            except Exception as exc:
                # A cluster may disallow editing pending requests. Release our
                # holds and still enable 24 GiB for future submissions.
                s.release_journal(mb,record,get_queue)
                tune_error=str(exc)
                updated=sum(len(mb.read(p).get('updated',[])) for p in record.glob('holds_*.json'))
                print('Pending request update was incomplete: '+tune_error,flush=True)
            s.adapt(mb,adapter)
            if (branch/'pending_submission.json').exists():raise RuntimeError('Ambiguous submission: no duplicate controller')
            rows=mb.submission_queue(branch,1,600)
            job=mb.submit(branch,'controller',rows)
            mb.atomic(record/'ACTIVE.json',dict(job=job,pending_workers_updated=updated,
                first_attempt_mib=24576,retry_mib=49152,controller_mib=16384,
                previous_adapter=s.PREVIOUS_TAG,
                pending_update_error=tune_error,time=mb.time.time()))
            print('Updated %d pending workers to 24 GiB. Already-running fits kept their allocations.'%updated,flush=True)
            print('New workers: 24 GiB; retries: 48 GiB. EM inputs, priors and progress unchanged.',flush=True)

def main():
    s.verify_self();p=argparse.ArgumentParser(description='Adjust informed EM worker memory without restarting fits.')
    p.add_argument('--branch',type=Path,default=s.DEFAULT_BRANCH);a=p.parse_args();install(a.branch)

if __name__=='__main__':
    try:main()
    except Exception as exc:print('STOP: '+str(exc),file=s.sys.stderr);s.sys.exit(1)
