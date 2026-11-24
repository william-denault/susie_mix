import argparse
from pathlib import Path
import support as s

def install(branch):
    branch=Path(branch).resolve();mb=s.load_runtime(branch)
    s.verify_previous_adapter(branch)
    adapter=branch/'resource_controls'/s.TAG;record=branch/'repairs'/s.TAG
    if adapter.is_symlink() or record.is_symlink() or branch not in adapter.resolve().parents or branch not in record.resolve().parents:
        raise RuntimeError('Unexpected account adapter path')
    s.copy_adapter(adapter);record.mkdir(parents=True,exist_ok=True)
    get_queue=lambda:s.queue(mb)
    with mb.lock(record/'.install.lock'),mb.lock(branch/'.launch.lock'):
        for name in ('ERROR.json','pending_submission.json'):
            if (branch/name).exists():raise RuntimeError('Inspect '+str(branch/name)+' before changing the submission account')
        if (branch/'DONE.json').exists():print('Experiment already complete; no jobs changed.');return
        rows=get_queue();s.check_workers(mb,branch,rows)
        if s.controller_is_adapted(mb,branch,adapter,rows):
            print('pi-dfreedman policy already active; existing gene jobs unchanged.');return
        preflight=s.preflight_account(branch,adapter)
        mb.atomic(record/'preflight.json',preflight)
        # Only controllers are replaced. Existing workers, including PENDING
        # ones, retain their job IDs, account, memory request and hold state.
        s.stop_controllers(mb,branch,record,get_queue)
        with s.wait_lock(mb,branch/'.controller.lock'):
            mb.verify_inputs(branch)
            for name in ('ERROR.json','pending_submission.json'):
                if (branch/name).exists():raise RuntimeError('Inspect '+str(branch/name)+' before controller replacement')
            # A final commit may have finished while preflight was running.
            if (branch/'DONE.json').exists():
                print('Experiment completed during handoff; no replacement needed.');return
            s.check_workers(mb,branch,get_queue())
            s.adapt(mb,adapter)
            rows=mb.submission_queue(branch,1,600)
            job=mb.submit(branch,'controller',rows)
            mb.atomic(record/'ACTIVE.json',dict(job=job,account=s.ACCOUNT,
                first_attempt_mib=24576,retry_mib=49152,controller_mib=16384,
                previous_adapter=s.PREVIOUS_TAG,existing_worker_jobs_changed=0,time=mb.time.time()))
            print('Future submissions use '+s.ACCOUNT+': workers 24 GiB, retries 48 GiB, controllers 16 GiB.',flush=True)
            print('Existing gene jobs retain their accounts and allocations; no workers stopped or requeued.',flush=True)
            print('EM results, priors, rho, batch plan and progress remain in the same project directory.',flush=True)

def main():
    s.verify_self();p=argparse.ArgumentParser(description='Use pi-dfreedman for future informed EM submissions.')
    p.add_argument('--branch',type=Path,default=s.DEFAULT_BRANCH);a=p.parse_args();install(a.branch)

if __name__=='__main__':
    try:main()
    except Exception as exc:print('STOP: '+str(exc),file=s.sys.stderr);s.sys.exit(1)
