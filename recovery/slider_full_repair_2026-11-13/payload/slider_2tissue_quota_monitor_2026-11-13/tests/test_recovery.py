import contextlib, hashlib, importlib.util, json, os, shutil, subprocess, sys, tempfile, time, unittest
from pathlib import Path
from unittest.mock import patch

HERE=Path(__file__).resolve().parents[1]
PROJECT=HERE.parents[1]
BASE=PROJECT/'recovery/slider_2tissue_parallel_2026-11-13/runtime'
CLEAN_BASE=PROJECT/'recovery/slider_cleanup_000_022_2026-11-13'
sys.path.insert(0,str(BASE))
def load(name,p):
    spec=importlib.util.spec_from_file_location(name,str(p));m=importlib.util.module_from_spec(spec)
    sys.modules[name]=m;spec.loader.exec_module(m);return m
qr=load('quota_report',HERE/'quota_report.py')
r=load('quota_recovery',HERE/'recover.py')
runner=load('run',BASE/'run.py')
q=load('quota_retry',HERE/'quota_retry.py')
c=load('concurrent_cleanup',HERE/'cleanup_update/cleanup.py')
updated=load('updated_run',HERE/'run_updated.py')
QUOTA='''>>> Capacity Filesystem: project2 (GPFS)
mstephens        blocks (group)       20.65T     43.49T     44.49T     none
                 files  (group)      7119975    7329800    8062780     none
dfreedman        blocks (group)      200.15G    500.00G    550.00G     none
                 files  (group)         6776     575000     632500     none
'''
def put(p,b=b'fixture'):p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(b)
def jsonput(p,x):put(p,r.encoded(x))
@contextlib.contextmanager
def no_lock(p):yield

class RecoveryTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory(prefix='squarem-quota-test-');self.base=Path(self.temp.name).resolve()
        self.root=self.base/'two';self.root.mkdir()
        self.clean=self.base/'cleanup';self.archive=self.base/'archive';self.archive.mkdir()
        self.report_dir=self.base/'reports';self.report_dir.mkdir()
        self.patches=[patch.object(r,'ROOT',self.root),patch.object(r,'CLEAN',self.clean),
                      patch.object(qr,'REPORT_DIR',self.report_dir),
                      patch.object(r,'ARCHIVE',self.archive),patch.dict(os.environ,{'USER':'wdenault','SLURM_JOB_ID':'999'})]
        for p in self.patches:p.start()
        self.snapshot()
        runner.mb.HASH_CACHE.clear()
    def snapshot(self,report=QUOTA):
        used,soft,hard=qr.numbers(report)
        jsonput(self.report_dir/'live_quota.json',dict(schema=1,ok=True,checked=time.time(),host='login1',
            command=qr.QUOTA_COMMAND,filesystem='project2',group='mstephens',report=report,
            report_sha256=hashlib.sha256(report.encode()).hexdigest(),used=used,soft=soft,hard=hard))
    def tearDown(self):
        for p in reversed(self.patches):p.stop()
        self.temp.cleanup()
    def receipt(self,d,g):
        put(d/'input.rds');put(d/'results'/(g+'.rds'));put(d/'summaries'/(g+'.rds'))
        files={sub+'/'+g+'.rds':dict(stamp=runner.mb.stamp(d/sub/(g+'.rds'))) for sub in ['results','summaries']}
        jsonput(d/'receipts'/(g+'.json'),dict(gene=g,input_sha256=r.sha(d/'input.rds'),files=files))
    def fixture(self):
        shutil.copytree(str(BASE),str(self.root/'code'))
        shutil.copytree(str(CLEAN_BASE),str(self.clean))
        jsonput(self.archive/'PLAN.json',dict(progress=196))
        cfg=dict(id='two_tissue_20261112',scheduler='parallel_independent_arms_v1',passes=6,batches=61)
        jsonput(self.root/'config.json',cfg)
        jsonput(self.root/'minibatch_config.json',dict(sha256=r.sha(self.root/'config.json')))
        warm=self.root/'evaluations/eval_00000';self.receipt(warm,'B')
        d=self.root/'evaluations/eval_00130'
        e=dict(directory=str(d),genes=['A','B'],stage=130,name='Kidney_wide',phase='trial',warm='',warm_paths={'B':str(warm)})
        jsonput(d/'input.json',e);put(d/'input.rds')
        self.receipt(d,'B')
        for g in ['A','B']:self.receipt(self.root/'cache/prepared',g)
        state=dict(parallel_version=1,currents={'0':e},arms=[dict(warm_by_gene={'B':str(warm)},weights=[.2,.8])])
        jsonput(self.root/'state.json',state)
        jsonput(self.root/'ERROR.json',dict(error='Three attempts exhausted; no gene skipped: A',job='50150329'))
        for n in ['prior_history.csv','evaluation_history.csv','seed/model.rds','preparation.json']:put(self.root/n)
        entries=[]
        for i in range(1,4):
            td=self.root/'tasks'/('task_%06d'%i);entries.append(str(td))
            task=dict(directory=str(td),stage=130,stage_dir=str(d),genes=['A'],input_sha256=r.sha(d/'input.rds'))
            jsonput(td/'task.json',task);jsonput(td/'submission.json',dict(job=str(100+i),task=task))
            put(td/('worker_%s_1.err'%(100+i)),b'OSError: [Errno 122] Disk quota exceeded\n')
        jsonput(d/'task_index.json',entries)
        return d
    def test_quota_numbers_and_group_selection(self):
        self.assertEqual(r.quota_numbers(QUOTA),(7119975,7329800,8062780))
        with self.assertRaises(RuntimeError):r.quota_numbers('other files 100 200 300')
    def test_quota_headroom_guard(self):
        with patch.object(r,'output') as call:
            r.check_quota(self.root)
            call.assert_not_called()
        self.snapshot(QUOTA.replace('7119975','7319975'))
        with self.assertRaises(RuntimeError):r.check_quota(self.root)
    def test_allowance_bounded_and_input_specific(self):
        d=self.root/'evaluations/eval_00130';put(d/'input.rds')
        p=self.root/'repairs/quota_resume_2026-11-13/allowances.json'
        jsonput(p,{d.name:{'A':dict(previous_attempts=3,allowed_attempts=4,input_sha256=r.sha(d/'input.rds'))}})
        jsonput(self.root/'code/quota_retry_policy.json',dict(allowances_sha256=r.sha(p)))
        self.assertEqual(q.limits(self.root,d,['A','B']),{'A':4,'B':3})
        put(d/'input.rds',b'changed input')
        with self.assertRaises(RuntimeError):q.limits(self.root,d,['A'])
    def test_allowance_file_tampering(self):
        d=self.root/'evaluations/eval_00130';put(d/'input.rds')
        p=self.root/'repairs/quota_resume_2026-11-13/allowances.json';jsonput(p,{})
        jsonput(self.root/'code/quota_retry_policy.json',dict(allowances_sha256=r.sha(p)))
        jsonput(p,{'tampered':True})
        with self.assertRaises(RuntimeError):q.limits(self.root,d,['A'])
    def test_other_failure_not_relabelled_quota(self):
        a=[dict(tail='Error: invalid model dimensions')]
        self.assertIsNone(r.quota_evidence(a,True))
        self.assertIsNotNone(r.quota_evidence([dict(tail='')],True))
        self.assertIsNone(r.quota_evidence([dict(tail='')],False))
    def test_cleanup_only_allows_exact_independent_jobs(self):
        two='/project2/mstephens/wdenault/susie_mix_2tissue'
        good='123_4|slide_online_f_two_tissue_20261112|RUNNING|None|'+two+'|'+two+'/code/worker_job '+two+'\n'
        with patch.object(c.subprocess,'check_output',return_value=good):c.quiet_queue()
        for bad in [good.replace(two+'/code/worker_job','/other/job'),good.replace('|'+two+'|','|/other|'),
                    good.replace('slide_online_f_two_tissue_20261112','slide_online_f_5af269')]:
            with patch.object(c.subprocess,'check_output',return_value=bad):
                with self.assertRaises(RuntimeError):c.quiet_queue()
    def test_storage_monitor_reads_snapshot_and_defers(self):
        with patch.object(qr.subprocess,'run') as command:
            self.assertTrue(q.storage_ok(self.root));self.assertTrue(q.storage_ok(self.root));command.assert_not_called()
        self.snapshot(QUOTA.replace('7119975','7319975'))
        self.assertFalse(q.storage_ok(self.root))
        self.snapshot()
        value=r.read(self.report_dir/'live_quota.json');value['checked']-=1000
        jsonput(self.report_dir/'live_quota.json',value)
        self.assertFalse(q.storage_ok(self.root))
    def test_failed_quota_is_not_accepted_and_preserves_diagnostic(self):
        value=r.read(self.report_dir/'live_quota.json');value.update(ok=False,error='missing quota dependency')
        jsonput(self.report_dir/'live_quota.json',value)
        self.assertFalse(q.storage_ok(self.root))
        saved=r.read(self.root/'quota_guard.json')
        self.assertFalse(saved['ok']);self.assertIn('missing quota dependency',saved['message'])
        self.assertFalse((self.root/'ERROR.json').exists())
    def test_unavailable_quota_does_not_modify_recovery_checkpoint(self):
        self.fixture()
        before={str(p):r.sha(p) for p in self.root.rglob('*') if p.is_file()}
        (self.report_dir/'live_quota.json').unlink()
        with patch.object(r,'lock',no_lock),patch.object(r,'queue',return_value=[]),\
             patch.object(r,'install_cleanup') as install:
            with self.assertRaises(RuntimeError):r.repair()
            install.assert_not_called()
        for p,h in before.items():self.assertEqual(r.sha(p),h)
        self.assertFalse((self.root/'repairs'/r.TAG/'PLAN.json').exists())
    def test_audit_preserves_complete_fits_and_grants_once(self):
        d=self.fixture();dest=self.root/'audit';dest.mkdir()
        before={str(p):r.sha(p) for p in self.root.rglob('*') if p.is_file()}
        plan=r.audit(self.root,runner,dest)
        self.assertEqual(plan['allowances'][d.name]['A']['allowed_attempts'],4)
        self.assertNotIn('B',plan['allowances'][d.name]);r.check_guards(plan)
        for p,h in before.items():self.assertEqual(r.sha(p),h)
    def test_audit_blocks_unrelated_error(self):
        self.fixture();dest=self.root/'audit';dest.mkdir()
        put(self.root/'tasks/task_000003/worker_103_1.err',b'Error: model fitting failed')
        with self.assertRaises(RuntimeError):r.audit(self.root,runner,dest)
        self.assertTrue((self.root/'ERROR.json').exists())
    def test_audit_blocks_changed_receipt_output(self):
        d=self.fixture();dest=self.root/'audit';dest.mkdir();put(d/'results/B.rds',b'bad data')
        with self.assertRaises(RuntimeError):r.audit(self.root,runner,dest)
    def test_full_repair_and_idempotence(self):
        self.fixture();before={n:r.sha(self.root/n) for n in ['state.json','config.json','prior_history.csv','evaluation_history.csv']}
        jobs=[]
        def submit(root,kind,rows,dependency=None):
            jobs.append((kind,dependency));jsonput(root/'last_controller.json',dict(kind='controller',task=None,job='555'))
            return '555'
        with patch.object(r,'lock',no_lock),patch.object(r,'queue',return_value=[]),patch.object(r,'output',side_effect=AssertionError('No quota subprocess in repair')),\
             patch.object(runner.mb,'queue',return_value=[]),patch.object(runner.mb,'submit',side_effect=submit):
            r.repair();r.repair()
        self.assertEqual(jobs,[('controller','999')])
        self.assertFalse((self.root/'ERROR.json').exists())
        for n,h in before.items():self.assertEqual(r.sha(self.root/n),h)
        r.verify_tree(self.root/'code',r.manifest((self.root/'code/SHA256SUMS').read_bytes()))
        self.assertEqual((self.root/'code/quota_report.py').read_bytes(),(HERE/'quota_report.py').read_bytes())
        self.assertIn('%Z|%o',(self.clean/'cleanup.py').read_text())
    def test_interrupted_install_resume(self):
        self.fixture()
        with patch.object(r,'lock',no_lock),patch.object(r,'queue',return_value=[]),patch.object(r,'output',return_value=QUOTA),\
             patch.object(r,'continue_once',side_effect=RuntimeError('interrupted before submit')):
            with self.assertRaises(RuntimeError):r.repair()
        dest=self.root/'repairs'/r.TAG
        self.assertTrue((dest/'INSTALLED.json').exists());self.assertFalse((self.root/'ERROR.json').exists())
        with patch.object(r,'lock',no_lock),patch.object(r,'queue',return_value=[]),patch.object(r,'output',return_value=QUOTA),\
             patch.object(r,'continue_once') as submit:
            r.repair();submit.assert_called_once()
    def test_live_jobs_block_repair(self):
        with self.assertRaises(RuntimeError):r.require_idle([dict(job='1',name=r.TWO_NAMES[0],state='PENDING',reason='BeginTime')])

    def test_waiter_submits_only_after_plan_finishes(self):
        jsonput(self.archive/'PLAN.json',{})
        events=[]
        def out(cmd):
            events.append(cmd[0])
            if cmd[0]=='sacct':return r.PLAN_JOB+'|COMPLETED|0:0\n'
            if cmd[0]=='sbatch':return '777\n'
            raise AssertionError(cmd)
        with patch.object(r,'HERE',self.base),patch.object(r,'lock',no_lock),\
             patch.object(r,'queue',side_effect=[[dict(job=r.PLAN_JOB)],[]]),\
             patch.object(r,'output',side_effect=out),patch.object(r.time,'sleep') as sleep:
            r.wait_and_submit()
        self.assertEqual(events,['sacct','sbatch']);sleep.assert_called_once_with(60)
        self.assertEqual(r.read(self.base/'repair_submission.json')['job'],'777')

    def test_waiter_never_blindly_resubmits_timeout(self):
        jsonput(self.archive/'PLAN.json',{});calls=[]
        def out(cmd):
            if cmd[0]=='sacct':return r.PLAN_JOB+'|COMPLETED|0:0\n'
            calls.append(cmd);raise subprocess.TimeoutExpired('sbatch',120)
        with patch.object(r,'HERE',self.base),patch.object(r,'lock',no_lock),patch.object(r,'queue',return_value=[]),\
             patch.object(r,'output',side_effect=out):
            with self.assertRaises(subprocess.TimeoutExpired):r.wait_and_submit()
            with self.assertRaises(RuntimeError):r.wait_and_submit()
        self.assertEqual(len(calls),1);self.assertTrue((self.base/'submission_pending.json').exists())

    def test_waiter_blocks_failed_plan(self):
        with patch.object(r,'HERE',self.base),patch.object(r,'lock',no_lock),patch.object(r,'queue',return_value=[]),\
             patch.object(r,'output',return_value=r.PLAN_JOB+'|FAILED|1:0\n') as out:
            with self.assertRaises(RuntimeError):r.wait_and_submit()
            self.assertEqual(out.call_args[0][0][0],'sacct')
        self.assertFalse((self.base/'submission_pending.json').exists())

    def test_replacement_submits_once_and_retains_old_receipt_and_plan(self):
        previous=self.base/'previous';jsonput(previous/'repair_submission.json',dict(job=r.FAILED_REPAIR))
        jsonput(self.archive/'PLAN.json',dict(progress=196))
        before=r.sha(self.archive/'PLAN.json');old=r.sha(previous/'repair_submission.json');commands=[]
        def out(cmd):
            commands.append(cmd)
            if cmd[0]=='sacct' and r.FAILED_REPAIR in cmd:return r.FAILED_REPAIR+'|slide_quota_repair|FAILED|1:0\n'
            if cmd[0]=='sacct':return r.PLAN_JOB+'|COMPLETED|0:0\n'
            if cmd[0]=='sbatch':return '778\n'
            raise AssertionError(cmd)
        with patch.object(r,'HERE',self.base),patch.object(r,'PREVIOUS',previous),patch.object(r,'lock',no_lock),\
             patch.object(r,'queue',return_value=[]),patch.object(r,'output',side_effect=out):
            r.retry_failed_repair();r.retry_failed_repair()
        self.assertEqual(sum(cmd[0]=='sbatch' for cmd in commands),1)
        self.assertEqual(r.sha(self.archive/'PLAN.json'),before)
        self.assertEqual(r.sha(previous/'repair_submission.json'),old)
        self.assertEqual(r.read(self.base/'repair_submission.json')['job'],'778')
    def test_replacement_refuses_active_or_unexpected_old_job(self):
        previous=self.base/'previous';jsonput(previous/'repair_submission.json',dict(job=r.FAILED_REPAIR))
        for record in ['slide_quota_repair|RUNNING|0:0','slide_quota_repair|COMPLETED|0:0','other|FAILED|1:0']:
            with patch.object(r,'HERE',self.base),patch.object(r,'PREVIOUS',previous),\
                 patch.object(r,'scheduler_read',return_value=r.FAILED_REPAIR+'|'+record+'\n'),\
                 patch.object(r,'wait_and_submit') as submit:
                with self.assertRaises(RuntimeError):r.retry_failed_repair()
                submit.assert_not_called()
    def test_replacement_preserves_ambiguous_submission_marker(self):
        previous=self.base/'previous';jsonput(previous/'submission_pending.json',dict(command=['sbatch']))
        with patch.object(r,'HERE',self.base),patch.object(r,'PREVIOUS',previous),patch.object(r,'wait_and_submit') as submit:
            with self.assertRaises(RuntimeError):r.retry_failed_repair()
            submit.assert_not_called()
        self.assertTrue((previous/'submission_pending.json').exists())
    def test_replacement_refuses_wrong_previous_receipt(self):
        previous=self.base/'previous';jsonput(previous/'repair_submission.json',dict(job='123'))
        with patch.object(r,'HERE',self.base),patch.object(r,'PREVIOUS',previous),patch.object(r,'wait_and_submit') as submit:
            with self.assertRaises(RuntimeError):r.retry_failed_repair()
            submit.assert_not_called()

    def test_controller_storage_wait_preserves_successor(self):
        jsonput(self.root/'config.json',dict(id='two_tissue_20261112'))
        with patch.object(updated.mb,'verify_code'),patch.object(updated.mb,'lock',no_lock),\
             patch.object(updated.mb,'queue',return_value=[]),patch.object(updated.mb,'submit') as submit,\
             patch.object(q,'storage_ok',return_value=False),patch.object(updated,'rrun') as fit:
            updated.control(self.root)
        submit.assert_called_once();self.assertEqual(submit.call_args[0][1],'controller');fit.assert_not_called()
        self.assertFalse((self.root/'ERROR.json').exists())

    def test_reviewed_attempt_budget_applied_by_runner(self):
        d=self.root/'evaluations/eval_00130';d.mkdir(parents=True)
        jsonput(self.root/'config.json',dict(id='two_tissue_20261112',workers=298))
        e=dict(genes=['A'],stage=130)
        with patch.object(updated,'prepare_input',return_value=d),patch.object(updated,'check_receipt',return_value=False),\
             patch.object(updated,'active_assignments',return_value=(set(),{'A':3},0)),\
             patch.object(q,'limits',return_value={'A':4}),patch.object(updated.mb,'submit') as submit:
            self.assertFalse(updated.submit_work(self.root,e,[],limit=0));submit.assert_not_called()
        with patch.object(updated,'prepare_input',return_value=d),patch.object(updated,'check_receipt',return_value=False),\
             patch.object(updated,'active_assignments',return_value=(set(),{'A':4},0)),\
             patch.object(q,'limits',return_value={'A':4}):
            with self.assertRaises(RuntimeError):updated.submit_work(self.root,e,[],limit=0)

if __name__=='__main__':unittest.main(verbosity=2)
