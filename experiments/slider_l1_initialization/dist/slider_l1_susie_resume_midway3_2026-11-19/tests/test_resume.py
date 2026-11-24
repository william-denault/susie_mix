import importlib.util
import contextlib
import io
import os
from pathlib import Path
import sys
from unittest.mock import patch
import unittest

BUNDLE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BUNDLE))
sys.path.insert(0,str(BUNDLE/'tests'))
import install as installer
import original_runtime as r
import baseline_fixtures as fixtures

class ResumeTests(fixtures.RepairTests):
    def setUp(self):
        super().setUp()
        p=patch.object(r,'HERE',BUNDLE/'baseline');p.start();self.patches.append(p)

    def stopped(self):
        cfg=self.prepare();self.passing_report(cfg);r.full(self.root)
        r.submit(self.root,cfg,'full_original_1','worker','full',[4,5,6],1)
        r.submit(self.root,cfg,'full_original_2','worker','full',[5],2)
        self.gene_receipt(4)
        (self.root/'genes/gene_000005').mkdir(exist_ok=True)
        (self.root/'genes/gene_000005/checkpoint.rds').write_bytes(b'preserve successful tissues')
        r.atomic(self.root/'full_failures.json',{'5':dict(index=5,state='FAILED',attempts=2,last_job='105_0')})
        r.atomic(self.root/'full_ERROR.json',dict(error='Safety stop: five genes exhausted both attempts'))
        self.rows=[]
        self.states=''.join(j['job']+('|' if j['kind']!='worker' else '_'+str(k)+'|')+'FAILED|1:0\n'
          for j in r.b.jobs(self.root) for k in (range(len(j['indices'])) if j['kind']=='worker' else [0]))
        return cfg

    def repaired(self):
        self.stopped();code=installer.install(self.root)
        rt=installer.runtime_at(code)
        (code/'environment').mkdir(exist_ok=True)
        r.atomic(code/'environment/ENV_READY.json',dict(config_sha256=r.b.digest(self.root/'config.json'),sha256={}))
        return code,rt

    def test_install_preserves_all_completed_partial_and_history(self):
        self.stopped()
        paths=[p for name in ('code','genes','inputs','reports/smoke','jobs') for p in (self.root/name).rglob('*') if p.is_file()]
        paths += [self.root/'config.json',self.root/'CONFIG_SHA256',self.root/'full_failures.json']
        before={p:p.read_bytes() for p in paths}
        code=installer.install(self.root)
        for p,data in before.items():self.assertEqual(p.read_bytes(),data)
        state=r.b.read(code/'install_state.json')
        self.assertEqual(state['completed_indices'],[1,2,3,4]);self.assertEqual(state['retry_indices'],[5,6])
        self.assertFalse((self.root/'full_ERROR.json').exists())
        self.assertTrue((code/'archive/full_ERROR.json').exists())
        n=len(self.calls);installer.install(self.root);self.assertEqual(n,len(self.calls))

    def test_active_original_worker_blocks_install_without_mutation(self):
        self.stopped();job=r.b.jobs(self.root)[-1]
        self.rows=[dict(job=job['job']+'_0',name=job['name'],state='RUNNING')]
        with self.assertRaisesRegex(RuntimeError,'active jobs'):installer.install(self.root)
        self.assertFalse((self.root/'repairs').exists());self.assertTrue((self.root/'full_ERROR.json').exists())

    def test_missing_accounting_blocks_new_generation(self):
        self.stopped();self.states=''
        with self.assertRaisesRegex(RuntimeError,'terminal Slurm'):installer.install(self.root)
        self.assertFalse((self.root/'repairs').exists())

    def test_changed_completed_fit_blocks_install(self):
        self.stopped();(self.root/'genes/gene_000004/gene_likelihoods.rds').write_bytes(b'corrupted')
        with self.assertRaisesRegex(RuntimeError,'Completed gene table changed'):installer.install(self.root)
        self.assertFalse((self.root/'repairs').exists())

    def test_fresh_planning_retries_failed_and_drained_unfinished_genes(self):
        code,rt=self.repaired();cfg=rt.config(self.root)
        with patch.dict(os.environ,{'SLURM_JOB_ID':'900'}),patch.object(rt.time,'sleep',side_effect=fixtures.StopTick):
            with self.assertRaises(fixtures.StopTick):rt.controller(self.root,cfg,'full')
        new=[j for j in r.b.jobs(self.root) if j.get('repair_id')]
        self.assertEqual(len(new),1);self.assertEqual(new[0]['indices'],[5,6]);self.assertEqual(new[0]['attempt'],1)
        self.assertIn('--mem=24G',new[0]['command']);self.assertIn(str(code/'job.sh'),new[0]['command'])
        self.assertEqual(r.b.read(self.root/'full_heartbeat.json')['completed'],4)
        self.assertEqual(r.b.read(self.root/'full_heartbeat.json')['failed'],0)

    def test_new_failures_still_have_limit_and_old_failures_not_cleared(self):
        code,rt=self.repaired();cfg=rt.config(self.root)
        r.atomic(self.root/'full_susie_resume_failures.json',{str(i):dict(state='FAILED') for i in range(5,10)})
        with patch.dict(os.environ,{'SLURM_JOB_ID':'900'}):
            with self.assertRaisesRegex(RuntimeError,'five genes'):rt.controller(self.root,cfg,'full')
        self.assertTrue((self.root/'full_failures.json').exists())

    def test_completed_worker_never_refits_in_new_runtime(self):
        code,rt=self.repaired();cfg=rt.config(self.root)
        with patch.dict(os.environ,{'SLURM_ARRAY_TASK_ID':'0'}),patch.object(rt.subprocess,'check_call') as call:
            rt.worker(self.root,cfg,dict(indices=[4],attempt=1));call.assert_not_called()

    def test_second_new_attempt_requests_48G(self):
        code,rt=self.repaired();cfg=rt.config(self.root)
        rt.submit(self.root,cfg,'full_new_retry','worker','full',[5],2)
        self.assertIn('--mem=48G',self.calls[-1])

    def test_environment_first_and_repeated_start_no_duplicate(self):
        self.stopped();code=installer.install(self.root)
        installer.resume(self.root,code)
        jobs=[j for j in r.b.jobs(self.root) if j.get('repair_id')]
        self.assertEqual([j['kind'] for j in jobs],['environment'])
        self.assertIn('--mem=16G',jobs[0]['command']);self.assertIn('--cpus-per-task=2',jobs[0]['command'])
        n=len(self.calls);installer.resume(self.root,code)
        self.assertEqual(len(self.calls),n)

    def test_environment_tamper_refused(self):
        code,rt=self.repaired();p=code/'environment/library.path';p.write_text('original')
        r.atomic(code/'environment/ENV_READY.json',dict(config_sha256=r.b.digest(self.root/'config.json'),sha256={str(p):r.b.digest(p)}))
        p.write_text('changed')
        with self.assertRaisesRegex(RuntimeError,'environment changed'):installer.resume(self.root,code)

    def test_environment_job_launches_controller_only_after_success(self):
        self.stopped();code=installer.install(self.root);installer.resume(self.root,code)
        rt=installer.runtime_at(code)
        job=next(j for j in r.b.jobs(self.root) if j['kind']=='environment')
        def certify(root,installed):
            self.assertEqual(installed,code)
            (code/'environment').mkdir(exist_ok=True)
            r.atomic(code/'environment/ENV_READY.json',dict(config_sha256=r.b.digest(root/'config.json'),sha256={}))
        with patch.dict(os.environ,{'SLURM_JOB_ID':job['job'],'SLURM_JOB_ACCOUNT':'pi-dfreedman','SLURM_JOB_PARTITION':'caslake'}),patch.object(rt.subprocess,'check_call') as call,patch.object(installer,'certify_environment',side_effect=certify):
            rt.run_job(self.root,job['key'])
            self.assertIn(str(code/'prepare_environment.sh'),call.call_args[0][0])
        controllers=[j for j in r.b.jobs(self.root) if j.get('repair_id') and j['kind']=='controller']
        self.assertEqual(len(controllers),1)
        self.assertIn('--dependency=afterok:'+job['job'],controllers[0]['command'])

    def test_environment_failure_submits_no_controller_or_genes(self):
        self.stopped();code=installer.install(self.root);installer.resume(self.root,code)
        rt=installer.runtime_at(code);job=next(j for j in r.b.jobs(self.root) if j['kind']=='environment')
        with patch.dict(os.environ,{'SLURM_JOB_ID':job['job'],'SLURM_JOB_ACCOUNT':'pi-dfreedman','SLURM_JOB_PARTITION':'caslake'}),patch.object(rt.subprocess,'check_call',side_effect=RuntimeError('package check failed')):
            with self.assertRaisesRegex(RuntimeError,'package check failed'):rt.run_job(self.root,job['key'])
        self.assertEqual([j['kind'] for j in r.b.jobs(self.root) if j.get('repair_id')],['environment'])

    def test_repair_code_tamper_refused(self):
        code,rt=self.repaired();(code/'susie_fit.R').write_text('tampered')
        with self.assertRaisesRegex(RuntimeError,'Changed/missing bundle'):rt.config(self.root)

    def test_install_audit_tamper_refused(self):
        code,rt=self.repaired();state=r.b.read(code/'install_state.json');state['legacy_job_keys']=[];r.atomic(code/'install_state.json',state)
        with self.assertRaisesRegex(RuntimeError,'installation changed'):rt.config(self.root)

    def test_status_labels_old_heartbeat_and_suppresses_old_errors(self):
        code,rt=self.repaired()
        r.atomic(self.root/'full_heartbeat.json',dict(completed=1,failed=7))
        r.atomic(self.root/'errors/gene_000005_attempt_2.json',dict(error='OLD OPTIMIZER FAILURE'))
        text=io.StringIO()
        with contextlib.redirect_stdout(text):rt.status(self.root)
        self.assertIn('completed genes reused at installation: 4',text.getvalue())
        self.assertIn('Previous heartbeat is stale',text.getvalue())
        self.assertNotIn('OLD OPTIMIZER FAILURE',text.getvalue())

if __name__=='__main__':unittest.main(verbosity=2)
