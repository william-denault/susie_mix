def submit(branch,kind,rows,task=None,dependency=None):
    cfg=read(branch/'config.json');ctl,worker=names(cfg)
    pending=branch/'pending_submission.json'
    if pending.exists(): raise RuntimeError('Ambiguous previous submission; inspect '+str(pending))
    if not safe_window(rows,cfg): raise RuntimeError('Unsafe submission window')
    count=len(task['genes']) if task else 1
    if len(rows)+count>submission_budget(rows,cfg):
        raise RuntimeError('Submission would consume the 300-job budget or an external controller successor slot')
    logs=Path(task['directory']) if task else branch/'logs';logs.mkdir(parents=True,exist_ok=True)
    memory_mib=resource_memory(branch,task)
    cmd=['sbatch','--parsable','--export=ALL','--account='+RESOURCE_ACCOUNT,'--mem='+str(memory_mib),'--time=23:00:00',
         '--exclude=midway2-0003,midway2-0011','--chdir='+str(branch),
         '--job-name='+(worker if task else ctl),
         '--output='+str(logs/('worker_%A_%a.out' if task else 'control_%j.out')),
         '--error='+str(logs/('worker_%A_%a.err' if task else 'control_%j.err'))]
    if task: cmd+=['--array=1-'+str(count)]
    else:
        cmd+=['--begin=now+1minutes']
        if dependency: cmd+=['--dependency=afterany:'+dependency]
    script=branch/'code/worker_job' if task else RESOURCE_DIR/'controller_job'
    cmd += [str(script),str(branch)]
    if task: cmd.append(str(Path(task['directory'])/'task.json'))
    else: cmd.append(str(RESOURCE_DIR))
    payload=dict(kind=kind,command=cmd,time=time.time(),task=task,requested_memory_mib=memory_mib,requested_account=RESOURCE_ACCOUNT)
    atomic(pending,payload)
    # Never replay an ambiguous sbatch call. A worker's unique log directory
    # plus accounting can instead recover a lost positive acknowledgement.
    try:
        response=subprocess.check_output(cmd,universal_newlines=True,stderr=subprocess.PIPE,timeout=SUBMIT_TIMEOUT_SECONDS).strip().split(';')[0]
    except (subprocess.TimeoutExpired,subprocess.CalledProcessError,OSError) as exc:
        detail=str(getattr(exc,'stderr','') or '')
        print('Submission response failed: '+str(exc)+' '+detail,file=sys.stderr,flush=True)
        if not task or not transient_queue_error(exc):raise
        payload['ack_error']=dict(message=str(exc),stderr=detail,time=time.time())
        atomic(pending,payload)
        import submission_receipts
        payload=submission_receipts.wait_for_receipt(branch,sys.modules[__name__],payload)
        response=payload['job']
    if not response.isdigit():
        if not task:raise RuntimeError('Ambiguous sbatch response; inspect pending_submission.json')
        import submission_receipts
        payload=submission_receipts.wait_for_receipt(branch,sys.modules[__name__],payload)
        response=payload['job']
    job=response;payload['job']=job
    if task: atomic(Path(task['directory'])/'submission.json',payload)
    else: atomic(branch/'last_controller.json',payload)
    pending.unlink()
    print('Submitted '+kind+' '+job,flush=True)
    return job
